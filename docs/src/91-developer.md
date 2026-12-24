# Development and verification

## Invariants and source layout

`src/types` defines metadata and the two isbits payloads. Only construct
trusted payloads after validating input or establishing membership from
a table, projection or exact embedding. `src/codec` shares buffer checks,
table construction and read-only view behavior. `src/projection/modes.jl` defines
the ordered pair and its queries. `stochastic.jl` checks widths and samples
and defines the three stochastic decisions. `project.jl` rounds the
magnitude index and resolves overflow by saturation mode. `src/encode` and `src/decode`
contain scalar and batch kernels and mapped reductions.

The 108 forward tables contain 49,152 bytes of Float32 payload. They are
built from the format equations and treated as immutable. A reverse-table
prefix hit is only a candidate. Check the full host value on raw input.
The hash widths and multipliers in `src/encode/validation.jl` follow
the format index. Only the 18 formats that use byte shuffles have layouts.
Initialization checks for collisions. Packed decode tables are built only
for formats that use them with at least one carrier. AVX2 kernels handle
whole blocks and leave scalar tails. Julia 1.13 and targets without AVX2
use portable loops. On Julia 1.14 the feature check follows the compilation
target, so `-Cgeneric` also exercises the portable implementation.

For four-bit AVX2 decoding, a single register holds the high 16 bits of
all 16 Float32 entries. SIMD.jl widens eight codes to UInt32 once. The low
three bits index the lanes with a dynamic LLVM permutation. Bit 3 selects
a shift of 0 or 16 bits, and a mask clears the low half of each result.
The same unpacking feeds batch decoding and fused sums over byte codes.
Wide codes are range-checked before batch unpacking. The reduction keeps
four independent accumulators and its original addition order.

Format relationships use a precomputed 108 by 108 byte matrix. The 110
code-preserving pairs include the two directions between signed extended
(3, 1) and (3, 2). Another 1,269 pairs preserve every number but change
some codes. The other 10,285 pairs require target membership checks.
Valum embeddings reuse canonical bits. Code conversions can lazily publish
a 256-entry UInt16 mapping with 256 marking invalid entries. Publication
uses acquire/release atomics. Concurrent first calls may build equivalent
complete tables. A scalar conversion never populates the cache.

## Reproducing checks

Run from the repository root on Julia 1.14.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. --startup-file=no -t4 test/runtests.jl
julia --project=. --startup-file=no -Cgeneric test/runtests.jl
julia --project=. examples/projection.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
julia --project=. -O3 -t1 benchmark/codecs.jl 4p2sf
julia --project=. -O3 -t1 benchmark/projection.jl
```

`test/codecs.jl` independently enumerates significands. `test/projection.jl`
checks midpoint neighbors and special inputs. `test/projection_pair.jl`
checks policy composition, indexed samples and exact stochastic thresholds. `test/transcode.jl` checks
every pair mapping against independently enumerated numbers and exercises
public conversions and concurrent first use. The manual executes examples
and checks public docstrings. Keep optimization decisions separate from
conformance tests. Measurement details are in `benchmark/README.md`.
