# Projection

A `Projection` holds an ordered pair of rounding and saturation modes.
Each of the nine rounding choices works with all three saturation modes.
Choose the format separately. `p(f, x)`, `f(x, p)` and `project(f, x, p)`
return the same canonical Valum. `f(x)` still requires exact membership.

```@example projection
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
p = Projection(RoundNearest, SatFinite)
@assert roundof(p) === RoundNearest && satof(p) === SatFinite
@assert p(f, 1.25) === project(f, 1.25, p) === f(1.25, p)
f.([1.0, 1.25, 1.5], p)
```

The separate arguments in `project(f, x, rounding, saturation)` and
`f(x, rounding, saturation)` construct the same policy. The input retains
its Float32 or Float64 precision until rounding. Use `encode` on the result
to get the code.

## Deterministic rounding

| Mode | Rule |
|---|---|
| `RoundNearest` | Choose the closer point. At a tie choose the even magnitude index. |
| `RoundNearestTiesAway` | Choose the closer point. At a tie increase the magnitude. |
| `RoundUp` | Toward positive infinity |
| `RoundDown` | Toward negative infinity |
| `RoundToZero` | Toward zero |
| `RoundToOdd` | Keep exact points. For an inexact input select the odd adjacent magnitude index. |

The magnitude index counts grid points from zero, continuing beyond the
finite endpoint before saturation. Its parity matters even at precision one.
In signed finite (4, 2), 1.25 is exactly halfway between 1 and 1.5.

```@example projection
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
@assert project(f, 1.25, RoundNearest, SatFinite) === f(1.0)
@assert f(1.25, RoundNearestTiesAway, SatFinite) === f(1.5)
valueof(f(nextfloat(1.25), RoundNearest, SatFinite))
```

## Stochastic samples

Choose `StochasticA(n, bits)`, `StochasticB(n, bits)` or `StochasticC(n, bits)`.
The caller supplies `0 ≤ n ≤ 16` and an integer `0 ≤ bits < 2^n`.
A scalar policy reuses that sample on every call. For separate samples,
pass a vector and select `p[i]`. The vector is live and each selected
sample is checked on access. The package never draws random bits.
A deterministic policy satisfies `p[i] === p`. For a stochastic vector,
`p[i]` captures the current sample, so later edits only affect future selections.
An unindexed sequence raises `ArgumentError` when applied to a scalar.
Widths outside `0:16` and out-of-range sample values raise `DomainError`.
At width zero the only valid sample is zero.

```@example projection
samples = UInt16[0, 3]
q = Projection(StochasticA(2, samples), SatFinite)
ys = [q[i](f, 1.125) for i in eachindex(samples)]
@assert ys == [f(1.0), f(1.5)]
ys
```

Multiply the fractional part of the scaled magnitude by `2^n`. Variant A
takes the floor, B rounds to nearest with ties up and C rounds to nearest
with ties to even. Increase the magnitude index if that integer plus the
sample reaches `2^n`. At a fixed width, uniformly distributed samples give
the probabilities defined by these quantized decisions.

In signed finite (4, 2), 1.0625 is one eighth of the way from 1 to 1.5.
With two bits the scaled fraction is 0.5. Variant B rounds it to 1,
while C resolves the tie to the even integer 0.

```@example projection
@assert f(1.0625, Projection(StochasticB(2, 3), SatFinite)) === f(1.5)
@assert f(1.0625, Projection(StochasticC(2, 3), SatFinite)) === f(1.0)
```

## Saturation

Saturation follows rounding. NaN stays NaN and a rounded zero becomes
positive zero, including a negative input that rounds to zero in an
unsigned format.

- `SatFinite` clamps to the finite range, including infinite inputs.
- `SatPropagate` preserves representable input infinities and clamps
  finite overflow and unrepresentable infinities.
- `SatNone` clamps finite overflow when rounding points back toward the
  finite range. Otherwise it uses the corresponding infinity when available
  and NaN when unavailable. An infinite input always uses this last rule,
  regardless of rounding direction.

```@example projection
g = Binary(4, 2, SIGNED, EXTENDED)
@assert g(4.0, RoundNearest, SatPropagate) === g(2.0)
@assert g(Inf, RoundNearest, SatPropagate) === g(Inf)
@assert g(4.0, RoundNearest, SatNone) === g(Inf)
codeof(encode(g(4.0, RoundDown, SatNone)))
```
