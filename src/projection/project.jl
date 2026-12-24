@inline _increment(::typeof(RoundNearest), r, m, neg) = (r > 0.5) | ((r == 0.5) & isodd(m))
@inline _increment(::typeof(RoundNearestTiesAway), r, m, neg) = r >= 0.5
@inline _increment(::typeof(RoundToZero), r, m, neg) = false
@inline _increment(::typeof(RoundUp), r, m, neg) = !neg & !iszero(r)
@inline _increment(::typeof(RoundDown), r, m, neg) = neg & !iszero(r)
@inline _increment(::typeof(RoundToOdd), r, m, neg) = iseven(m) & !iszero(r)

# Unbounded magnitude code. Carry across a binade advances the code by one.
# The parity of m implements the P=1 rule as well as ordinary ties to even.
@inline function _magnitude_index(a::Float64, p, b, neg, rm)
    # The caller supplies a positive finite magnitude. A host subnormal
    # always falls below the smallest target normal as well.
    word = reinterpret(UInt64, a)
    e = Int(word >> 52) - 1023
    if e < 1-b
        e = 1-b
        scaled = a * ldexp(1.0, p+b-2)
    else
        # Keep the fraction and replace the exponent with P-1.
        scaled = reinterpret(Float64, (word & 0x000fffffffffffff) | (UInt64(1022+p) << 52))
    end
    # By construction 0 ≤ scaled < 2^P ≤ 128.
    offset = (e+b-1) << (p-1)
    # For P > 1 the offset is even, so rounding the significand alone
    # resolves ties correctly. At P = 1 the full index decides parity.
    if rm === RoundNearest && p > 1
        return offset + unsafe_trunc(Int, round(scaled))
    end
    whole = unsafe_trunc(Int, scaled)
    m = offset + whole
    m + _increment(rm, scaled-whole, m, neg)
end

# Only out-of-range results reach these methods. Infinite inputs bypass
# rounding, so only finite overflow can be directed back to an endpoint.
@inline _clamp_overflow(::_Finite, infinite, supported, inward) = true
@inline _clamp_overflow(::_Propagate, infinite, supported, inward) = !(infinite && supported)
@inline _clamp_overflow(::_None, infinite, supported, inward) = !infinite && inward

@inline function _project_code(f::Binary{K, P}, x::_Host, policy::Projection) where {K, P}
    rm = roundof(policy)
    _checkformat(f)
    signed = is_signed(f)
    extended = is_extended(f)
    k, p = Int(K), Int(P)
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
        m = _magnitude_index(abs(Float64(x)), p, b, neg, rm)
        iszero(m) && return 0x00
        if !lower && m <= top
            return UInt8(signcode | m)
        end
    end
    # Here the rounded value is outside the destination's finite range.
    bound = lower ? 0 : signcode | top
    supported = extended && !lower
    exceptional = supported ? signcode | (top+1) : nan
    inward = (rm === RoundToZero) | (neg ? rm === RoundUp : rm === RoundDown)
    clamp = _clamp_overflow(satof(policy), infinite, supported, inward)
    UInt8(clamp ? bound : exceptional)
end

"""
    project(f, x, p::Projection)
    project(f, x, rounding, saturation)

Round the Float32 or Float64 input to target precision, then saturate and
return a canonical Valum. Equivalent calls are `p(f, x)`, `f(x, p)` and
`f(x, rounding, saturation)`. Use `p[i]` for a sequence of stochastic samples.
"""
@inline function project(f::Binary, x::_Host, p::Projection)
    c = _project_code(f, x, p)
    decode(Datum{typeof(f)}(_trusted, c))
end
project(::Binary, ::_Host, ::_Projection{<:_SampleSequence}) =
    throw(ArgumentError("select a scalar projection with p[i] before applying a sample sequence"))
@inline project(t::Type{<:BinaryFormat}, x::_Host, p::Projection) = project(Binary(t), x, p)
@inline project(f::_Format, x::_Host, r::_Rounding, s::_Saturation) = project(f, x, Projection(r, s))
@inline (f::Binary)(x::_Host, p::Projection) = project(f, x, p)
@inline (f::Binary)(x::_Host, r::_Rounding, s::_Saturation) = project(f, x, r, s)
@inline (p::Projection)(f::_Format, x::_Host) = project(f, x, p)
