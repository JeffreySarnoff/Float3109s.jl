# Float3109s.jl software design

[Read the ten-page design document](design.pdf) · [Run the examples](examples.jl) · [Browse the package manual](../../src/index.md)

[Projection as an ordered pair](projectionart.md) describes the current Julia interface, including stochastic samples up to 16 bits.

Float3109s gives each supported binary format two representations. A `Datum`
stores a code in one byte. A `Valum` stores its exact Float32 value in four
bytes. Both carry the format in their type. This lets the implementation
validate external data once and use specialized kernels on trusted inputs.

The document follows signed finite (4, 2) from code `0x04` through exact
conversion, rounding, vector access and AVX2 unpacking. It describes
[the package entry point](../../../src/Float3109s.jl) and its dependencies.
Source links follow the `main` branch. The [local P3109/D1 draft](../latest.pdf) supplies
numerical terminology. The [manual](../../src/45-codecs.md) describes how
to call the codecs.

## Find a decision

| Pages | Design question | Related files |
| --- | --- | --- |
| 2–3 | What guarantees travel with a value? | [Types](../../../src/types/) and [value tests](../../../test/values.jl) |
| 4–5 | When can a conversion change a number? | [Grid construction](../../../src/codec/tables.jl) and [projection](../../../src/projection/project.jl) |
| 6–7 | Who owns the result and when can a mapping be reused? | [Buffer checks](../../../src/codec/common.jl), [views](../../../src/codec/views.jl) and [transcoding](../../../src/encode/transcode.jl) |
| 8–9 | Which kernels reduce work and what do the tables cost? | [Decoding](../../../src/decode/batch.jl), [encoding](../../../src/encode/batch.jl) and [measurements](../../../benchmark/README.md) |
| 10 | Which invariants should a change preserve? | [Test suite](../../../test/runtests.jl) and [CI matrix](../../../.github/workflows/CI.yml) |

## Verify from the repository root

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. docs/specs/design/examples.jl
julia --project=. -t4 test/runtests.jl
julia --project=. -t4 -Cgeneric test/runtests.jl
```

The examples run in order. Their final block checks all 12,288 round trips,
the low bits used by packed decoding, the pair counts and the table payload
budget. These checks deliberately inspect private arrays. Round trips can
miss a shared error in both directions, so the [codec tests](../../../test/codecs.jl)
also compare against an independent grid calculation.

Page 9 uses the `4p2sf` rows at length 2,048 in the
[recorded codec measurements](../../../benchmark/codecs-current.csv).
To compare a local machine, run `julia --project=. -O3 -t1 benchmark/codecs.jl 4p2sf`.
Keep the CPU target, Julia version, input length and number of passes with
any replacement results.

## Rebuild the PDF

Use Typst 0.15.1 with Source Sans 3 and DejaVu Sans Mono. The template
allows Source Sans Pro or Libertinus Serif as fallbacks. Font substitution
can alter pagination.

```sh
cd docs/specs/design
typst compile design.typ design.pdf
```

Edit [design.typ](design.typ) for content and [style.typ](style.typ) for
layout and source links. The PDF reads named sections from
[examples.jl](examples.jl) at compile time. Keep the `# -- name` separators
intact. After a revision, check the source links, page numbers, reading
guide and chart against the corresponding files before publishing.
