# Projection

`project(f, x, rounding, saturation)` and `f(x, rounding, saturation)`
return a Valum. Both policies are required. The input retains its Float32
or Float64 precision until the rounding decision. Use `encode` on the result
when you want the code.

## Rounding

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
