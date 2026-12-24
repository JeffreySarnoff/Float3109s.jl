# Getting started

Use Julia 1.13 or later with the package project active. From the repository root,
install the project dependencies with
`julia --project=. -e 'using Pkg; Pkg.instantiate()'`. Then run `julia --project=. examples/projection.jl` or try the following interactively.

```@example start
using Float3109s
const B42SF = Binary(4, 2, SIGNED, FINITE)
d = Datum(B42SF, 0x04)
v = B42SF(1f0)
@assert decode(d) === v && encode(v) === d
(codeof(d), valueof(v))
```

`B42SF(1.125f0)` raises `DomainError` because 1.125 falls between 1 and 1.5.
Choose both rounding and saturation to allow a change of value.

```@example start
a = B42SF(1.125f0, RoundNearest, SatFinite)
b = B42SF(1.125f0, RoundUp, SatFinite)
@assert a === v && valueof(b) === 1.5f0
(valueof(a), valueof(b))
```

A different format can use a different code for the same number.

```@example start
g = Binary(8, 4, SIGNED, EXTENDED)
e = transcode(g, d)
@assert valueof(decode(e)) === 1f0
(codeof(d), codeof(e))
```
