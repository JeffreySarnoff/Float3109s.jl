# The sign, host exponent and leading P-1 fraction bits distinguish every
# signed non-NaN datum. Both domains share the same code for common values.
@inline _key(x,p) = Int(_bits(x) >> (24-p)) + 1

function _reverse_table(k,p)
    h = 1 << (k-1)
    a = zeros(UInt8, 1 << (8+p))
    for c in 0:2h-1
        c == h && continue
        x = _reference(k,p,true,false,c)
        a[_key(x,p)] = UInt8(c)
    end
    a[_key(Inf32,p)] = UInt8(h-1)
    a[_key(-Inf32,p)] = UInt8(2h-1)
    a
end
const _reverse = [_reverse_table(k,p) for k in 3:8 for p in 1:k-1]

@inline function _signed_scalar(f::Binary{K,P}, x) where {K,P}
    @inbounds c = _reverse[_slot(Int(K),Int(P))][_key(x,P)]
    ifelse(isnan(x),UInt8(1<<(K-1)),c)
end

# For a target subnormal, adding the minimum normal L puts the entire
# significand in the fraction field. The addition is exact on the datum set.
@inline function _magnitude(x, w, b, p)
    l = _pow2(1-b)
    base = UInt32(127-b) << 23
    ifelse(w < _bits(l), _bits(x+l)-_bits(l), w-base) >> (24-p)
end

@inline function _unsigned_encode(f::Binary{K,P}, x, ::Val{Batch}) where {K,P,Batch}
    b = 1 << (K-P)
    w = _bits(abs(x))
    last = UInt8((1<<K)-1)
    m = if K == 8 && P == 1
        (w>>23) + min(w>>22,UInt32(1))
    elseif P == 1
        base = UInt32(127-b)
        max(w>>23,base)-base
    elseif !Batch && P == 2
        # There is just one positive subnormal, with code 1.
        base = UInt32(127-b)<<1
        ifelse(iszero(w),UInt32(0),max(w>>22,base+0x01)-base)
    else
        _magnitude(x,w,b,P)
    end
    if Batch
        is_extended(f) && (last -= UInt8(x == Inf32))
        return ifelse(x < Inf32,m % UInt8,last)
    end
    is_extended(f) && (m = ifelse(w == 0x7f800000,UInt32(last)-0x01,m))
    ifelse(w > 0x7f800000,last,m % UInt8)
end

@inline _scalar_code(f,x) = is_signed(f) ? _signed_scalar(f,x) : _unsigned_encode(f,x,Val(false))

@noinline _not_datum(x) = throw(DomainError(x, "value is not exactly representable in this format"))

@inline function _validate(f::Binary{K}, c, x) where K
    # A lookup hit alone cannot establish membership. In particular,
    # the two signed endpoints have different meanings across domains.
    c < 1<<K || _not_datum(x)
    v = _decode(f,c)
    (v == x || (isnan(v) && isnan(x))) || _not_datum(x)
    nothing
end

@inline function _exact_code(f,x::Float32)
    _checkformat(f)
    c = _scalar_code(f,x)
    _validate(f,c,x)
    c
end

@inline function _exact32(x::Float64)
    y = Float32(x)
    (Float64(y) == x || isnan(x)) || _not_datum(x)
    y
end

@inline _canonical(x::Float32) = ifelse(isnan(x),NaN32,ifelse(iszero(x),0f0,x))
@inline function Valum(f::F,x::Float32) where {F<:Binary}
    _exact_code(f,x)
    Valum{F}(_trusted,_canonical(x))
end
Valum(f::Binary,x::Float64) = Valum(f,_exact32(x))
Valum(t::Type{<:BinaryFormat},x::_Host) = Valum(Binary(t),x)
Valum{F}(x::_Host) where {F<:Binary} = Valum(F(),x)
@inline (f::Binary)(x::_Host) = Valum(f,x)

"""
    encode(v::Valum)
    encode(format, x::Union{Float32,Float64})

Return a Datum. Raw numerical inputs must be exactly representable.
A valid Valum can be encoded directly without checking membership again.
"""
@inline encode(v::Valum{F}) where F = Datum{F}(_trusted,_scalar_code(F(),valueof(v)))
@inline encode(f::F,x::Float32) where {F<:Binary} = Datum{F}(_trusted,_exact_code(f,x))
encode(f::Binary,x::Float64) = encode(f,_exact32(x))
encode(t::Type{<:BinaryFormat},x::_Host) = encode(Binary(t),x)
