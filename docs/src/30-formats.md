# Binary formats

`Binary(K, P, signedness, domain)` creates a zero-field format. `K` counts
all bits and `P` includes the implicit leading significand bit. Both are
stored as `Int16` type parameters. Use `SIGNED` or `UNSIGNED` and `FINITE`
or `EXTENDED`. An extended format includes positive infinity and, when
signed, negative infinity. Both domains include NaN.

```@example
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
F = typeof(f)
@assert formatof(F) === formatof(Datum(f, 4)) === f
@assert signedness(F) === SIGNED && domain(f) === FINITE
(bitwidth(f), precisionof(F), is_signed(f), is_extended(F))
```

`Binary` accepts widths above two and positive precision up to `K-1`
for signed formats or `K` for unsigned formats. Descriptions can therefore
extend beyond the codec family. Codecs, typed payloads and projection
require `3 ≤ K ≤ 8` and `1 ≤ P < K`. Unsupported descriptions raise
`ArgumentError` at those boundaries.

`BinaryFormat` is the abstract descriptor. `BinaryFormat(K, P, S, D)`
takes tag types and constructs an abstract type without validating the bounds.
Use `Binary(T)` to normalize a fully specified descriptor. Query functions
return tag instances for both types and objects. The concrete tag types are
qualified names such as `Float3109s.SignedFormat`.
