@inline _increment(::typeof(RoundNearest),r,m,neg) = (r > 0.5) | ((r == 0.5) & isodd(m))
@inline _increment(::typeof(RoundNearestTiesAway),r,m,neg) = r >= 0.5
@inline _increment(::typeof(RoundToZero),r,m,neg) = false
@inline _increment(::typeof(RoundUp),r,m,neg) = !neg & !iszero(r)
@inline _increment(::typeof(RoundDown),r,m,neg) = neg & !iszero(r)
@inline _increment(::typeof(RoundToOdd),r,m,neg) = iseven(m) & !iszero(r)

# Unbounded magnitude code. Carry across a binade advances the code by one.
# The parity of m implements the P=1 rule as well as ordinary ties to even.
@inline function _magnitude_index(a::Float64,p,b,neg,rm)
    e = max(exponent(a),1-b)
    scaled = ldexp(a,p-1-e)
    whole = trunc(Int,scaled)
    m = ((e+b-1) << (p-1)) + whole
    m + _increment(rm,scaled-whole,m,neg)
end

@inline function _project_code(f::Binary{K,P},x::Union{Float32,Float64},
                         rm::_Deterministic,sat::_Saturation) where {K,P}
    _checkformat(f)
    signed = is_signed(f)
    extended = is_extended(f)
    k,p = Int(K),Int(P)
    b = 1 << (k-p-signed)
    h = 1 << (k-signed)
    nan = signed ? h : h-1
    top = h-1-(!signed)-extended
    isnan(x) && return UInt8(nan)
    iszero(x) && return 0x00
    neg = signbit(x)
    signcode = (neg & signed) ? h : 0
    lower = neg & !signed
    infinite = isinf(x)
    if !infinite
        m = _magnitude_index(abs(Float64(x)),p,b,neg,rm)
        iszero(m) && return 0x00
        if !lower && m <= top
            return UInt8(signcode | m)
        end
    end
    # Here the rounded value is outside the destination's finite range.
    bound = lower ? 0 : signcode | top
    exceptional = extended && !lower ? signcode | (top+1) : nan
    inward = (rm === RoundToZero) | (neg ? rm === RoundUp : rm === RoundDown)
    code = if sat === SatFinite
        bound
    elseif sat === SatPropagate
        infinite && extended && !lower ? exceptional : bound
    elseif sat === SatNone
        !infinite && inward ? bound : exceptional
    else
        throw(ArgumentError("unsupported saturation mode"))
    end
    UInt8(code)
end

"""
    project(format, x, rounding, saturation)
    f(x, rounding, saturation)

Round a Float32 or Float64 at target precision, apply saturation and
return the canonical Valum. Both policies must be supplied explicitly.
"""
@inline function project(f::Binary,x::_Host,r::_Deterministic,s::_Saturation)
    decode(Datum{typeof(f)}(_trusted,_project_code(f,x,r,s)))
end
project(t::Type{<:BinaryFormat},x::_Host,r::_Deterministic,s::_Saturation) =
    project(Binary(t),x,r,s)
@inline (f::Binary)(x::_Host,r::_Deterministic,s::_Saturation) = project(f,x,r,s)
