"""Saturation policy applied after rounding."""
abstract type SaturationMode end
struct _Finite <: SaturationMode end
struct _Propagate <: SaturationMode end
struct _None <: SaturationMode end
"""Clamp to the finite range, including infinite inputs."""
const SatFinite = _Finite()
"""Preserve representable infinities and clamp other out-of-range results."""
const SatPropagate = _Propagate()
"""Resolve overflow by rounding direction, signedness and domain."""
const SatNone = _None()
"""Round inexact values to an odd code. Exact inputs stay unchanged."""
const RoundToOdd = RoundingMode{:ToOdd}()
const _Saturation = Union{_None, _Finite, _Propagate}
const _Deterministic = Union{typeof(RoundNearest), typeof(RoundNearestTiesAway),
    typeof(RoundUp), typeof(RoundDown), typeof(RoundToZero), typeof(RoundToOdd)}

const _Rounding = Union{_Deterministic, _Stochastic}
const _SampleSequence = _Stochastic{V, T} where {V, T<:AbstractVector}

"""
    Projection(rounding, saturation)

Abstract type and constructor for an ordered rounding and saturation policy.
Apply a scalar policy as `p(f, x)`, `f(x, p)` or `project(f, x, p)`.
For a stochastic sample vector use `p[i]` to select and validate a scalar policy.
Deterministic policies satisfy `p[i] === p`. A scalar sample is reused on each call.
"""
abstract type Projection end
struct _Projection{R<:_Rounding, S<:_Saturation} <: Projection
    rounding::R
    saturation::S
end
Projection(r::_Rounding, s::_Saturation) = _Projection(r, s)
"""Return the rounding mode of a projection."""
roundof(p::_Projection) = p.rounding
"""Return the saturation mode of a projection."""
satof(p::_Projection) = p.saturation

Base.broadcastable(p::Projection) = Ref(p)
Base.getindex(p::_Projection{<:_Deterministic}, ::Integer) = p
@inline function Base.getindex(p::_Projection{<:_Stochastic{V, T}}, i::Integer) where {V, T<:AbstractVector}
    r = roundof(p)
    Projection(_sample(Val(V), r.n, r.bits[i]), satof(p))
end
