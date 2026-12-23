# Only P = 1 and P = K-1. The latter has uniform spacing.
@inline function _signed_edge(f::Binary{K,P}, c::UInt8) where {K,P}
    h = UInt32(1) << (K-1)
    m = UInt32(c) & (h-0x01)
    s = (UInt32(c) & h) << (32-K)
    z = if P == 1
        b = 1 << (K-2)
        ifelse(iszero(m), 0f0, _float((UInt32(127-b)+m) << 23))
    else
        Float32(m) * _pow2(1-P)
    end
    is_extended(f) && (z = ifelse(m == h-0x01, Inf32, z))
    ifelse(c == h, NaN32, _float(_bits(z) | s))
end

@inline function _exponent_decode(f::Binary{K}, c::UInt8, ::Val{Batch}) where {K,Batch}
    w = UInt32(c)
    last = UInt8((1<<K)-1)
    z = (w + ((127-(1<<(K-1))) % UInt32)) << 23
    # Code 1 of Binary8p1u is the Float32 subnormal 2^-127.
    v = K == 8 ? ifelse(w < 2, w<<22, z) : ifelse(iszero(w), UInt32(0), z)
    if is_extended(f) && Batch
        pair = _float(0x7f800000 | ((w & 0x01)<<22))
        return ifelse(c >= last-0x01, pair, _float(v))
    end
    is_extended(f) && (v = ifelse(c == last-0x01, 0x7f800000, v))
    ifelse(c == last, NaN32, _float(v))
end

@inline function _decode(f::Binary{K,P}, c::UInt8) where {K,P}
    if P == 1
        is_unsigned(f) && return _exponent_decode(f, c, Val(false))
        K <= 4 && is_extended(f) && return _signed_edge(f, c)
    end
    _lookup(_table(f), c)
end

"""
    decode(d::Datum)
    decode(format, code::Integer)

Return a Valum. Raw integers undergo a range check. Keep gradual underflow
enabled to preserve the smallest unsigned eight-bit precision-one value.
"""
@inline decode(d::Datum{F}) where F = Valum{F}(_trusted,_decode(F(),codeof(d)))
@inline decode(f::_Format,c::Integer) = decode(Datum(f,c))
