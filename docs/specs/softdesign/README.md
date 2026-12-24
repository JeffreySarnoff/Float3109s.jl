# Float3109s.jl · Julia software design

[Open the illustrated guide](softdesign.pdf) · [Read the executable walkthrough](walkthrough.jl) · [See the numerical design](../design/design.pdf)

The guide follows a signed finite four-bit format through Julia method
dispatch, validation, storage and generated code. Start with the linked map
on page 1. The **Trace** links open the files on `main`. See the
[projection design](../design/projectionart.md) for all 27 mode combinations.
Use the [package manual](../../src/index.md) for the public interface.

| Pages | Question | Local implementation |
| --- | --- | --- |
| 1–3 | How does a descriptor become a specialization and a table index? | [Module](../../../src/Float3109s.jl), [types](../../../src/types/Binary.jl), [tables](../../../src/codec/tables.jl) |
| 4–5 | Which calls reject inexact inputs and which round? | [Exact encoding](../../../src/encode/scalar.jl), [projection](../../../src/projection/project.jl) |
| 6–7 | When are inputs checked and who owns the resulting storage? | [Views](../../../src/decode/view.jl), [validation](../../../src/encode/validation.jl) |
| 8–9 | How do packed lanes and cached format conversions work? | [Decoding](../../../src/decode/batch.jl), [transcoding](../../../src/encode/transcode.jl) |
| 10–11 | When does reuse pay off and how can a change be verified? | [Measurements](../../../benchmark/README.md), [test suite](../../../test/runtests.jl) |

## Run the examples

Run from the repository root with the package dependencies installed.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -Cnative docs/specs/softdesign/walkthrough.jl
julia --project=. -Cgeneric docs/specs/softdesign/walkthrough.jl
julia --project=. -Cnative docs/specs/softdesign/walkthrough.jl --inspect
```

The walkthrough runs the printed examples in order, checks the private
table layout and tests both code widths around vector block sizes.
`--inspect` prints inferred types and LLVM for the wrapper and batch
method. On an AVX2 target it also prints native code for the four-bit
register loop. The observed instructions on page 11 describe one build.
Compiler revisions and CPU targets can change the instruction selection.

For the full suite and a local measurement of the example format, run

```sh
julia --project=. -t4 -e 'using Pkg; Pkg.test()'
julia --project=. -O3 -t1 benchmark/codecs.jl 4p2sf
```

The chart uses the [recorded CSV](../../../benchmark/codecs-current.csv)
for `4p2sf` at 2,048 inputs. Its rows are `sum_typed`, `materialize_sum`,
`eight_stream` and `eight_snapshot`. A buffered measurement includes
one decode into preallocated storage.

## Edit and build

[softdesign.typ](softdesign.typ) holds the chapters and editable vector
diagrams. [visual.typ](visual.typ) defines the layout, diagram primitives
and source revision. The PDF reads the code blocks from
[walkthrough.jl](walkthrough.jl) using the `# -- name` separators.
There are no external graphic assets or Typst package downloads.

With Typst 0.15.1, Source Sans 3 and DejaVu Sans Mono installed, run

```sh
cd docs/specs/softdesign
typst compile softdesign.typ softdesign.pdf
```

After editing, rerun the walkthrough, check the linked map against the
page headings and inspect the diagrams for wrapping. When updating the
source revision, recheck private method names, table sizes, format counts
and the benchmark rows before updating the diagrams.
