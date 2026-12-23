# One slot per ordered format pair. Publish only completed tables. Concurrent
# first calls can build identical tables, subsequent reads need no lock.
mutable struct _PairSlot
    @atomic table::Union{Nothing,Vector{UInt16}}
end
const _pairs = [_PairSlot(nothing) for _ in eachindex(_forward), _ in eachindex(_forward)]
const _invalid_code = UInt16(256)

@noinline function _build_pair(src::Vector{Float32},target)
    t = _validation[_tableindex(target)]
    a = fill(_invalid_code,256)
    for (i,x) in enumerate(src)
        code,valid = _packed_code(target,x,t)
        valid && (a[i] = UInt16(code))
    end
    a
end

@inline function _pair_table(source,target)
    slot = _pairs[_tableindex(source),_tableindex(target)]
    t = @atomic :acquire slot.table
    if isnothing(t)
        t = _build_pair(_table(source),target)
        @atomic :release slot.table = t
    end
    t
end

@noinline function _conversion_error(table,codes,src)
    for x in codes
        c = _code(x)
        c < length(src) || throw(DomainError(c,"code does not fit the source format"))
        table[Int(c)+1] == _invalid_code && _not_datum(src[Int(c)+1])
    end
    error("inconsistent conversion table")
end

function _convert_codes!(dst::Vector{T},codes,t,src,check) where T
    if check
        # Out-of-range byte codes and inexact conversions have bit 8 set.
        bits = UInt16(0)
        @inbounds @simd for x in codes
            bits |= t[Int(_code(x))+1]
        end
        bits < _invalid_code || _conversion_error(t,codes,src)
    end
    @inbounds @simd for i in eachindex(codes)
        dst[i] = _storecode(T,t[Int(_code(codes[i]))+1] % UInt8)
    end
    dst
end

function _transcode!(dst::Vector{T},target,v::_DecodedView) where T
    _checkformat(target)
    source = v.format
    route = _relation(source,target)
    codes = v.codes
    if isnothing(codes)
        _check_layout(dst)
        length(dst) == length(v) || throw(DimensionMismatch("codec buffer lengths differ"))
        # A full forward table is already in ascending code order.
        if route == _identical
            @inbounds for i in eachindex(dst)
                dst[i] = _storecode(T,UInt8(i-1))
            end
            return dst
        end
        t = _pair_table(source,target)
        if route == _partial
            @inbounds for i in eachindex(dst)
                t[i] == _invalid_code && _not_datum(_table(source)[i])
            end
        end
        @inbounds for i in eachindex(dst)
            dst[i] = _storecode(T,t[i] % UInt8)
        end
        return dst
    end
    _check_buffers(dst,codes)

    if route == _identical
        _check_codes(source,codes)
        if T === eltype(codes)
            return copyto!(dst,codes)
        end
        @inbounds @simd for i in eachindex(codes)
            dst[i] = _storecode(T,_code(codes[i]) % UInt8)
        end
        return dst
    end
    isempty(codes) && return dst
    if length(codes) == 1
        d = first(v)
        dst[1] = _storecode(T,codeof(encode(target,valueof(d))))
        return dst
    end
    # Only raw bytes narrower than the carrier require a range check here.
    check = route == _partial || (eltype(codes) === UInt8 && bitwidth(source) < 8)
    # The conversion table covers every byte, but UInt16 can exceed it.
    sizeof(eltype(codes)) > 1 && _check_codes(source,codes)
    t = _pair_table(source,target)
    if bitwidth(source) <= 4 && sizeof(eltype(codes)) == 1 && sizeof(T) == 1 &&
        length(codes) >= 16 && (Base.@cpu_supports x86_64 avx2)
        return _small_convert!(dst,codes,t,_table(source),check)
    end
    _convert_codes!(dst,codes,t,_table(source),check)
end

"""
    transcode(target, x::BinaryValue)

Change the format exactly, keeping the representation. Raise `DomainError`
if the target lacks the value. Scalar calls do not populate the pair cache.
"""
@inline function transcode(target::_Format,d::Datum{F}) where F
    g = formatof(target)
    _checkformat(g)
    route = _relation(F(),g)
    route == _identical && return Datum{typeof(g)}(_trusted,codeof(d))
    x = valueof(decode(d))
    c = route == _partial ? _exact_code(g,x) : _scalar_code(g,x)
    Datum{typeof(g)}(_trusted,c)
end

@inline function transcode(target::_Format,v::Valum{F}) where F
    g = formatof(target)
    _checkformat(g)
    _relation(F(),g) == _partial && _exact_code(g,valueof(v))
    Valum{typeof(g)}(_trusted,valueof(v))
end

"""
    transcode!(dst, src)
    transcode!(dst, target, source, codes)
    transcode!(dst, target, decodedview(source, codes))

Convert typed Datum or Valum vectors or raw codes exactly. Use disjoint
vectors of equal length. Validate the whole input before writing. Return
`dst`. Changing codes can cache a 512-byte mapping per ordered format pair.
"""
transcode!(dst::Vector{T},target::_Format,v::_DecodedView) where {T<:UIntDatum} =
    _transcode!(dst,formatof(target),v)
transcode!(dst::Vector{T},target::_Format,source::_Format,codes::Vector{U}) where {T<:UIntDatum,U<:UIntDatum} =
    transcode!(dst,target,decodedview(source,codes))
transcode!(dst::Vector{Datum{G}},src::Vector{Datum{F}}) where {F,G} =
    _transcode!(dst,G(),decodedview(src))
function transcode!(dst::Vector{Valum{G}},src::Vector{Valum{F}}) where {F,G}
    _check_buffers(dst,src)
    g = G()
    _checkformat(g)
    _checkformat(F())
    F === G && return copyto!(dst,src)
    if _relation(F(),g) == _partial
        _valid_batch(g,src) || _invalid_batch(g,src)
    end
    @inbounds @simd for i in eachindex(src)
        dst[i] = Valum{G}(_trusted,valueof(src[i]))
    end
    dst
end

encode!(dst::Vector{T},target::_Format,v::_DecodedView) where {T<:UIntDatum} =
    transcode!(dst,target,v)
encode!(dst::Vector{Datum{F}},v::_DecodedView) where F = _transcode!(dst,F(),v)

# The first 16 mapping entries fit in two registers, one for invalid flags
# and one for codes. Reject high source bits before using a shuffle result.
@noinline function _small_convert!(dst,codes,t,src,check)
    (Base.@cpu_supports x86_64 avx2) || return _convert_codes!(dst,codes,t,src,check)
    stop = length(codes) ÷ 16 * 16
    invalid = _lanes16(j -> VecElement((t[j] >> 8) % UInt8))
    mapping = _lanes16(j -> VecElement(t[j] % UInt8))
    bad = _lanes16(_ -> VecElement(0x00))
    GC.@preserve codes dst begin
        if check
            for i in 1:16:stop
                x = unsafe_load(Ptr{_B16}(pointer(codes,i)))
                flags = _shuffle16(invalid,x)
                bad = let prev = bad
                    _lanes16(j -> VecElement(prev[j].value | (x[j].value & 0xf0) | flags[j].value))
                end
            end
            any(v -> v.value != 0,bad) && _conversion_error(t,codes,src)
            @inbounds for i in stop+1:length(codes)
                t[Int(_code(codes[i]))+1] == _invalid_code && _conversion_error(t,codes,src)
            end
        end
        for i in 1:16:stop
            x = unsafe_load(Ptr{_B16}(pointer(codes,i)))
            unsafe_store!(Ptr{_B16}(pointer(dst,i)),_shuffle16(mapping,x))
        end
    end
    @inbounds for i in stop+1:length(codes)
        dst[i] = _storecode(eltype(dst),t[Int(_code(codes[i]))+1] % UInt8)
    end
    dst
end
