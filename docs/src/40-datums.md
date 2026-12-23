# Equality and identity

`Datum` compares and hashes by format and code. Its byte has no numerical
ordering. `Valum` compares numerically across formats and with host machine
floats and integers. Its hash is the Float32 hash. Use `isequal` for
dictionary and set semantics, including NaN and signed host zero.

```@example
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
g = Binary(8, 4, SIGNED, EXTENDED)
v = f(1.0)
@assert v == g(1f0) && hash(v) == hash(1)
@assert !sameformat(v, g(1f0))
@assert samedatum(v, encode(v))
n = f(NaN)
@assert n != n && isequal(n, g(NaN)) && samedatum(n, encode(n))
@assert f(-0.0) === f(0.0) && !isequal(f(0.0), -0.0)
(valueof(v), Float64(v))
```

`sameformat` accepts formats, typed values and their types. `samedatum`
requires two values in the same format and accepts either representation.
`is_finite(v)` tests the domain tag. `isfinite(v)` tests the number itself.
