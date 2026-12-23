struct _DecodedView{F,C} <: _CodecView{Valum{F}}
    format::F
    codes::C
    function _DecodedView(f::Binary,codes)
        _checkformat(f)
        isnothing(codes) || _check_layout(codes)
        new{typeof(f),typeof(codes)}(f,codes)
    end
end

"""
    decodedview(format)
    decodedview(format, codes)
    decodedview(datums)

Read Valums in code order or from a live vector. Mutating the source
affects subsequent reads. Use `collect` to obtain an independent vector.
`sum(valueof, view)` accumulates in Float32 and can reorder additions.
"""
decodedview(f::_Format) = _DecodedView(formatof(f),nothing)
decodedview(f::_Format,codes::Vector{T}) where {T<:UIntDatum} = _DecodedView(formatof(f),codes)
decodedview(src::Vector{Datum{F}}) where F = _DecodedView(F(),src)

Base.size(v::_DecodedView) = isnothing(v.codes) ? (1<<Int(bitwidth(v.format)),) : size(v.codes)
@inline function Base.getindex(v::_DecodedView{F},i::Int) where F
    @boundscheck checkbounds(v,i)
    isnothing(v.codes) && return Valum{F}(_trusted,@inbounds _table(v.format)[i])
    c = @inbounds v.codes[i]
    c isa Datum ? decode(c) : decode(v.format,c)
end

function Base.collect(v::_DecodedView{F}) where F
    dst = Vector{Valum{F}}(undef,length(v))
    if isnothing(v.codes)
        table = _table(v.format)
        @inbounds for i in eachindex(dst)
            dst[i] = Valum{F}(_trusted,table[i])
        end
        return dst
    end
    decode!(dst,v.codes)
end

# Express the lane additions as a single LLVM operation. Scalar tuple
# addition caused extra lane shuffles on Julia 1.14.0-rc1.
@inline _add8(a,b) = Base.llvmcall("""
    %s = fadd <8 x float> %0, %1
    ret <8 x float> %s
    """,_V8,Tuple{_V8,_V8},a,b)

@inline function _sum_block(table,src,i,k)
    x = unsafe_load(Ptr{_B8}(pointer(src,i)))
    _register_values(table,table,x,k)
end

# Called after validation for byte carriers only. Four independent
# accumulators overlap the latency of successive vector additions.
@noinline function _register_sum(f::Binary{K},src) where K
    (Base.@cpu_supports x86_64 avx2) || return _indexed_sum(_table(f),src)
    t = K == 3 ? _table(f) : _packed_forward[_tableindex(f)]
    r1 = r2 = r3 = r4 = ntuple(_ -> VecElement(0f0),Val(8))
    stop = length(src) ÷ 32 * 32
    GC.@preserve src t begin
        table = unsafe_load(Ptr{_V8}(pointer(t)))
        for i in 1:32:stop
            r1 = _add8(r1,_sum_block(table,src,i,Val(K)))
            r2 = _add8(r2,_sum_block(table,src,i+8,Val(K)))
            r3 = _add8(r3,_sum_block(table,src,i+16,Val(K)))
            r4 = _add8(r4,_sum_block(table,src,i+24,Val(K)))
        end
    end
    lanes = _add8(_add8(r1,r2),_add8(r3,r4))
    s = sum(j -> lanes[j].value,1:8)
    @inbounds for i in stop+1:length(src)
        s += _lookup(_table(f),_code(src[i]))
    end
    s
end

function _indexed_sum(t,src)
    s = 0f0
    @inbounds @simd for i in eachindex(src)
        s += _lookup(t,_code(src[i]))
    end
    s
end

function Base.sum(::typeof(valueof),v::_DecodedView; kwargs...)
    isempty(kwargs) || return sum(x -> valueof(x),v;init=0f0,kwargs...)
    f,src = v.format,v.codes
    isnothing(src) && return sum(_table(f))
    _check_codes(f,src)
    if bitwidth(f) <= 4 && sizeof(eltype(src)) == 1 && length(src) >= 32 &&
       (Base.@cpu_supports x86_64 avx2)
        return _register_sum(f,src)
    end
    _indexed_sum(_table(f),src)
end

# A dense snapshot already contains the numerical payload. Match the
# Float32 accumulator of the indexed path without a conversion array.
function Base.sum(::typeof(valueof),xs::Vector{Valum{F}};kwargs...) where F
    isempty(kwargs) || return sum(x -> valueof(x),xs;init=0f0,kwargs...)
    total = 0f0
    @inbounds @simd for i in eachindex(xs)
        total += valueof(xs[i])
    end
    total
end
