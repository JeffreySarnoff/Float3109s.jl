@inline function _signed_bulk(f::Binary{K,P}, x) where {K,P}
    a = abs(x)
    b = 1 << (K-P-1)
    h = UInt32(1) << (K-1)
    m = if P == K-1
        # Adding this offset puts the uniform grid index in the low byte.
        _bits(a + _pow2(24-P))
    elseif P == 1
        base = UInt32(127-b)<<23
        (max(_bits(a),base)-base)>>23
    else
        _magnitude(a,_bits(a),b,P)
    end
    is_extended(f) && (m = ifelse(a == Inf32,h-0x01,m))
    (ifelse(isnan(x),h,m) | ifelse(x < 0f0,h,UInt32(0))) % UInt8
end

@inline _bulk_code(f,x) = is_signed(f) ? _signed_bulk(f,x) : _unsigned_encode(f,x,Val(true))
@inline function _encode_batch!(dst::Vector{T}, f::Binary{K,P}, src) where {T,K,P}
    _checkformat(f)
    _check_buffers(dst,src)
    avx = (Base.@cpu_supports x86_64 avx2)
    if eltype(src) === Float32
        # Validate before writing. Only rescan in order on an error.
        if _register_check(f) && avx
            _register_validate(f,src)
        else
            _valid_batch(f,src) || _invalid_batch(f,src)
        end
    end
    if avx && sizeof(T) == 1 && _register_write(f) && length(src) >= 16
        return _shuffle_codes(dst,f,src,Val(false))
    end
    @inbounds @simd for i in eachindex(src)
        dst[i] = _storecode(T,_bulk_code(f,_value(src[i])))
    end
    dst
end

"""
    encode!(dst::Vector{Datum{F}}, src)
    encode!(codes, format, values::Vector{Float32})

Encode Valums of the same format or exact Float32 inputs. The destination
must be disjoint and equally long. Raw codes can be UInt8 or UInt16.
Decoded views use [`transcode!`](@ref). Return the destination.
"""
@inline encode!(dst::Vector{Datum{F}},src::Vector{Valum{F}}) where F = _encode_batch!(dst,F(),src)
@inline encode!(dst::Vector{Datum{F}},src::Vector{Float32}) where F = _encode_batch!(dst,F(),src)
@inline encode!(dst::Vector{T},f::_Format,src::Vector{Float32}) where {T<:UIntDatum} =
    _encode_batch!(dst,formatof(f),src)
