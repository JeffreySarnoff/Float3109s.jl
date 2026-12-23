# Scope

The implementation follows the binary format and deterministic projection
rules in §§4.2 and 4.7 of `docs/specs/latest.pdf`. Exact conversion covers
108 formats and 12,288 format/code combinations. Keep gradual underflow
enabled. Code 1 of unsigned (8, 1) represents the Float32 subnormal
`2.0^-127`.

Projection supports six deterministic rounding modes and three saturation
policies. Stochastic rounding and general target-format arithmetic are
outside this API. Extract the host value to compute explicitly. Rounding
a host intermediate can lose information before projection.

```@example
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
a = f(1.25f0 + 2f0^-30, RoundNearest, SatFinite)
b = f(1.25 + 2.0^-30, RoundNearest, SatFinite)
@assert a === f(1.0) && b === f(1.5)
(valueof(a), valueof(b))
```

In this example the Float32 sum loses the increment and lands on the
tie. Float64 preserves this increment but can lose smaller ones.
