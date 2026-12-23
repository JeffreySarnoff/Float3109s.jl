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
const _Saturation = Union{_None,_Finite,_Propagate}
const _Deterministic = Union{typeof(RoundNearest),typeof(RoundNearestTiesAway),
    typeof(RoundUp),typeof(RoundDown),typeof(RoundToZero),typeof(RoundToOdd)}
