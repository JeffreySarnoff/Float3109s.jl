# Scope

The implementation follows the binary format and projection
rules in §§4.2 and 4.7 of `docs/specs/latest.pdf`. Exact conversion covers
108 formats and 12,288 format/code combinations. Keep gradual underflow
enabled. Code 1 of unsigned (8, 1) represents the Float32 subnormal
`2.0^-127`.

Projection supports six deterministic rounding modes, three stochastic variants
with up to 16 caller-supplied bits and three saturation policies. The package
provides indexed policies for sample vectors. General target-format arithmetic
and block operators remain outside the interface. Rounding a host intermediate
can lose information before projection.

```@example
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
p = Projection(RoundNearest, SatFinite)
a = f(1.25f0 + 2f0^-30, p)
b = f(1.25 + 2.0^-30, p)
@assert a === f(1.0) && b === f(1.5)
(valueof(a), valueof(b))
```

In this example the Float32 sum loses the increment and lands on the
tie. Float64 preserves this increment but can lose smaller ones.
