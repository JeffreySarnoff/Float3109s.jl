# For e=0 the provisional normal has an implicit leading one. Remove it
# and raise the exponent by one in the fused correction.
@inline function _fused_decode(f::Binary{K,P}, c) where {K,P}
    w = UInt32(c)
    b = 1 << (K-P)
    z = _float((w << (24-P)) + (UInt32(127-b) << 23))
    low = fma(z, 2f0, -_pow2(1-b))
    v = ifelse(w < UInt32(1)<<(P-1), low, z)
    ifelse(c == UInt8((1<<K)-1), NaN32, v)
end

const _U16x8 = NTuple{8,VecElement{UInt16}}
const _U32x8 = NTuple{8,VecElement{UInt32}}
@inline _permute8(t::_V8, x::_B8) = _permute8(t,Vec{8,UInt32}(Vec(x)).data)
@inline function _permute8(t::_V8, x::_U32x8)
    Base.llvmcall(("""
    declare <8 x float> @llvm.x86.avx2.permps(<8 x float>, <8 x i32>)
    define <8 x float> @entry(<8 x float> %t, <8 x i32> %idx) alwaysinline {
      %r = call <8 x float> @llvm.x86.avx2.permps(<8 x float> %t, <8 x i32> %idx)
      ret <8 x float> %r
    }
    ""","entry"), _V8, Tuple{_V8,_U32x8}, t, x)
end

# Keep arithmetic for the faster edge cases and avoid two registers
# for UInt16 unsigned finite grids where the measured gain was marginal.
@inline function _use_registers(f::Binary{K,P},wide) where {K,P}
    K <= 4 && return true
    K == 5 || return false
    if is_signed(f)
        return is_extended(f) ? (wide || P != 2) : P in (2,3)
    end
    is_extended(f) ? (wide || P != 1) : (!wide && P >= 3)
end

# Keep dense indices through K=5. K=3 reads the original Float32 table.
# Each group of 16 codes occupies eight lanes. Code bit 3 selects the
# upper or lower half of a lane. The omitted Float32 bits are all zero.
const _packed_forward = let
    packed = fill(Float32[],_tableindex(Binary(5,4,SIGNED,EXTENDED)))
    for k in 4:5, p in 1:k-1, s in (UNSIGNED,SIGNED), d in (FINITE,EXTENDED)
        f = Binary(k,p,s,d)
        (_use_registers(f,false) || _use_registers(f,true)) || continue
        table = _table(f)
        @assert all(x -> _bits(x) & 0xffff == 0, table)
        packed[_tableindex(f)] = [
            _float(_bits(table[i+j]) | (_bits(table[i+j+8]) >> 16))
            for i in 0:16:length(table)-1 for j in 1:8]
    end
    packed
end

# The permutation uses the low three bits. Bit 3 selects the packed half
# by shifting it into the high 16 bits of the Float32 representation.
@inline function _unpack4(table, x)
    codes = Vec{8,UInt32}(Vec(x))
    words = reinterpret(Vec{8,UInt32}, Vec(_permute8(table,codes.data)))
    shifts = (codes & UInt32(8)) << 1
    reinterpret(Vec{8,Float32}, (words << shifts) & 0xffff0000).data
end

@inline function _register_values(a,b,x,::Val{K}) where K
    K == 4 && return _unpack4(a,x)
    lo = _permute8(a,x)
    K == 3 && return lo
    hi = _permute8(b,x)
    ntuple(Val(8)) do j
        code = UInt32(x[j].value)
        word = _bits(ifelse(code < 16,lo[j],hi[j]).value)
        VecElement(_float((word << ((code & 0x08) << 1)) & 0xffff0000))
    end
end

# Range checks precede narrowing, including for UInt16 input.
@noinline function _register_decode!(dst,src,table,packed,::Val{K}) where K
    _has_avx2() || return _decode_loop!(_lookup,dst,src,table)
    blocks = length(src) ÷ 8
    GC.@preserve packed src dst begin
        a = unsafe_load(Ptr{_V8}(pointer(packed)))
        b = K == 5 ? unsafe_load(Ptr{_V8}(pointer(packed,9))) : a
        # Use unaligned block loads. Only complete blocks reach this loop.
        T = sizeof(eltype(src)) == 1 ? _B8 : _U16x8
        input = Ptr{T}(pointer(src))
        output = Ptr{_V8}(pointer(dst))
        @inbounds for i in 1:blocks
            x = unsafe_load(input,i)
            # Four-bit unpacking widens either carrier directly to UInt32.
            codes = (K == 4 || T === _B8) ? x : Vec{8,UInt8}(Vec(x)).data
            unsafe_store!(output,_register_values(a,b,codes,Val(K)),i)
        end
    end
    @inbounds for i in (8 * blocks + 1):length(src)
        dst[i] = _storevalue(eltype(dst),_lookup(table,_code(src[i])))
    end
    dst
end

@inline _batch_exponent(f,c) = _exponent_decode(f,c,Val(true))

@inline function _decode_loop!(op::O, dst, src, arg) where O
    @inbounds @simd for i in eachindex(src)
        dst[i] = _storevalue(eltype(dst),op(arg,_code(src[i]) % UInt8))
    end
    dst
end

function _decode_batch!(dst, f::Binary{K,P}, src) where {K,P}
    _checkformat(f)
    _check_buffers(dst,src)
    _check_codes(f,src)
    if _use_registers(f,sizeof(eltype(src)) == 2) && _has_avx2()
        table = _table(f)
        packed = K == 3 ? table : @inbounds(_packed_forward[_tableindex(f)])
        return _register_decode!(dst,src,table,packed,Val(K))
    end
    if is_signed(f)
        # Use the large-batch path from the first measured large size.
        if K >= 5 && ((P == 1 && is_finite(f)) ||
                       (P == K-1 && (is_finite(f) || length(src) >= 262144)))
            return _decode_loop!(_signed_edge,dst,src,f)
        end
    elseif P == 1 && !(K == 8 && is_extended(f))
        return _decode_loop!(_batch_exponent,dst,src,f)
    elseif is_finite(f)
        return _decode_loop!(_fused_decode,dst,src,f)
    end
    _decode_loop!(_lookup,dst,src,_table(f))
end

"""
    decode!(dst::Vector{Valum{F}}, src)
    decode!(values::Vector{Float32}, format, codes)

Decode Datums of the same format or raw UInt8/UInt16 codes into an equally
long disjoint destination. Invalid codes leave the destination unchanged.
"""
decode!(dst::Vector{Valum{F}},src::Vector{Datum{F}}) where F = _decode_batch!(dst,F(),src)
decode!(dst::Vector{Valum{F}},src::Vector{T}) where {F,T<:UIntDatum} = _decode_batch!(dst,F(),src)
decode!(dst::Vector{Float32},f::_Format,src::Vector{T}) where {T<:UIntDatum} =
    _decode_batch!(dst,formatof(f),src)
