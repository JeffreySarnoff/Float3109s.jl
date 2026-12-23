# Include one extra fraction bit to distinguish Binary8p1u's 2^-127 from zero.
@inline _prefix_shift(f::Binary{K,P}) where {K,P} =
    is_unsigned(f) && K == 8 && P == 1 ? 22 : 24-Int(P)
@inline _keybits(f,x) = _bits(is_signed(f) ? x : abs(x))

# Collision-free (hash width, odd multiplier) pairs in _tableindex order.
# Arithmetic-only formats keep their index but need no shuffle layout.
const _layouts = (
    (3, UInt32(3286131599)), # 3p1uf
    (3, UInt32(3211253665)), # 3p1ue
    (3, UInt32(411255697)), # 3p1sf
    (4, UInt32(2237005085)), # 3p1se
    (3, UInt32(464491619)), # 3p2uf
    (3, UInt32(6106969)), # 3p2ue
    (3, UInt32(411255697)), # 3p2sf
    (4, UInt32(2237005085)), # 3p2se
    (4, UInt32(872334657)), # 4p1uf
    (5, UInt32(2178787981)), # 4p1ue
    nothing,               # 4p1sf
    (5, UInt32(237196311)), # 4p1se
    (4, UInt32(2125700233)), # 4p2uf
    (4, UInt32(2125700233)), # 4p2ue
    (4, UInt32(3286131599)), # 4p2sf
    (4, UInt32(411255697)), # 4p2se
    (4, UInt32(3361720455)), # 4p3uf
    (5, UInt32(2211365841)), # 4p3ue
    nothing,               # 4p3sf
    (4, UInt32(1326037653)), # 4p3se
)
@inline _layout(f) = _layouts[_tableindex(f)]
@inline function _hashindex(f,x)
    width,mul = _layout(f)
    (_keybits(f,x)*mul) >> (32-width)
end

function _build_validation(f,hashed)
    n = hashed ? 1<<first(_layout(f)) : 1<<(32-is_unsigned(f)-_prefix_shift(f))
    a = zeros(UInt32,n)
    seen = falses(n)
    for (i,x) in enumerate(_table(f))
        isnan(x) && continue
        key = hashed ? _hashindex(f,x) : _keybits(f,x) >> _prefix_shift(f)
        j = Int(key)+1
        @assert !seen[j] && _bits(x) & 0xff == 0
        seen[j] = true
        a[j] = _bits(x) | UInt32(i-1)
    end
    a
end

@inline _register_check(f::Binary{K}) where K = K == 3 && (is_unsigned(f) || is_finite(f))
@inline _register_write(f::Binary{K,P}) where {K,P} =
    K == 3 || (K == 4 && !(is_signed(f) && is_finite(f) && P != 2))

const _validation, _hashed, _shuffle_tables = let
    direct,small,bytes = Vector{UInt32}[],Vector{UInt32}[],Vector{UInt8}[]
    for k in 3:8, p in 1:k-1, s in (UNSIGNED,SIGNED), d in (FINITE,EXTENDED)
        f = Binary(k,p,s,d)
        push!(direct,_build_validation(f,false))
        if _register_write(f)
            a = _build_validation(f,true)
            k == 3 && push!(small,_register_check(f) ? a : UInt32[])
            # The shuffle loads at least one entire 16-byte register.
            push!(bytes,vcat(map(x -> x % UInt8,a),zeros(UInt8,max(0,16-length(a)))))
        elseif k == 4
            push!(bytes,UInt8[])
        end
    end
    direct,small,bytes
end

# Empty slots match only zero, which is valid in every format. Compare
# every input bit, including the low bits discarded by the index.
@inline function _matches(x,entry)
    word = ifelse(iszero(x),UInt32(0),_bits(x))
    ((entry & 0xffffff00) == word) | isnan(x)
end

@noinline function _invalid_batch(f,src)
    for item in src
        x = _value(item)
        _validate(f,_scalar_code(f,x),x)
    end
    error("inconsistent batch validation")
end

@inline function _valid_batch(f,src)
    table = @inbounds _validation[_tableindex(f)]
    good = true
    @inbounds @simd for item in src
        x = _value(item)
        key = _keybits(f,x) >> _prefix_shift(f)
        good &= _matches(x,table[Int(key)+1])
    end
    good
end

# Eight exact entries fit in one validation register for selected K=3 formats.
@noinline function _register_validate(f,src)
    (Base.@cpu_supports x86_64 avx2) || error("AVX2 required")
    table = _hashed[_tableindex(f)]
    @assert length(table) == 8
    stop = length(src) ÷ 8 * 8
    bad = ntuple(_ -> VecElement(UInt32(0)),Val(8))
    GC.@preserve table src begin
        a = unsafe_load(Ptr{_V8}(pointer(table)))
        for i in 1:8:stop
            x = unsafe_load(Ptr{_V8}(pointer(src,i)))
            idx = ntuple(j -> VecElement(_hashindex(f,x[j].value) % UInt8),Val(8))
            lo = _permute8(a,idx)
            bad = let prev = bad
                ntuple(Val(8)) do j
                    ok = _matches(x[j].value,_bits(lo[j].value))
                    VecElement(prev[j].value | UInt32(!ok))
                end
            end
        end
    end
    any(v -> !iszero(v.value),bad) && _invalid_batch(f,src)
    @inbounds for i in stop+1:length(src)
        _validate(f,_scalar_code(f,src[i]),src[i])
    end
    nothing
end

@inline _nanbyte(f::Binary{K}) where K = UInt8(is_signed(f) ? 1<<(K-1) : (1<<K)-1)

# The packed entry has a code in the low byte and exact value bits above it.
@inline function _packed_code(f,x,t)
    index = _keybits(f,x) >> _prefix_shift(f)
    entry = @inbounds t[Int(index)+1]
    ifelse(isnan(x),_nanbyte(f),entry % UInt8), _matches(x,entry)
end
