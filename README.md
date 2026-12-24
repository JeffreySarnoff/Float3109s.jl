# Float3109s.jl

Float3109s represents the small binary formats in the [local draft](docs/specs/latest.pdf).
It supports 108 combinations of width (3 through 8 bits), precision (1 through
width minus one), signedness and domain. Use Julia 1.13 or later. Julia 1.14 enables the AVX2 kernels on supported x86-64 targets.

```julia
using Float3109s

const B42SF = Binary(4, 2, SIGNED, FINITE)
d = Datum(B42SF, 0x04)
v = B42SF(1f0)
@assert decode(d) === v && encode(v) === d
@assert codeof(d) === 0x04 && valueof(v) === 1f0

# Exact construction rejects 1.125. Reuse a projection to round it.
const NearestFinite = Projection(RoundNearest, SatFinite)
@assert B42SF(1.125f0, NearestFinite) === v
@assert valueof(B42SF(1.125f0, RoundUp, SatFinite)) === 1.5f0

g = Binary(8, 4, SIGNED, EXTENDED)
@assert valueof(decode(transcode(g, d))) === 1f0
```

A `Datum` stores one validated byte. A `Valum` stores the exact numerical
member in four bytes. Both carry the format in their type. Use `decodedview(f)`
for read-only access to the fixed format table, `decodedview(f, codes)` to
follow a sequence of codes, and `decode!` to fill a reusable buffer.

[Projection](docs/src/46-projection.md) combines rounding and saturation.
Choose any of six deterministic modes or three stochastic variants with
up to 16 caller-supplied bits. See the [design](docs/specs/design/projectionart.md)
for the threshold rules and measurements.

Start with the [manual](docs/src/index.md), run the [example](examples/projection.jl)
or consult the [benchmarks](benchmark/README.md). For a local checkout, run
`julia --project=. -e 'using Pkg; Pkg.test()'` in the repository root.
