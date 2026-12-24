# Measuring Float3109s

Run from the repository root with Julia 1.14. The codec script accepts
optional format labels. For example, `4p2sf` denotes width 4, precision 2,
signed, finite. Omit the labels to measure all 108 formats.

```sh
julia --project=. -O3 -t1 benchmark/codecs.jl 4p2sf 8p4se
julia --project=. -O3 -t1 benchmark/transcode.jl
```

[Codec measurements](codecs-current.csv) and [pair measurements](transcode-current.csv)
use Julia 1.14.0-rc1, LLVM 23.1.4, one thread pinned to logical CPU 2 of an
Intel Core i9-14900K with AVX2. Each row gives the median of nine warmed
trials, in ns per input element, and bytes allocated per warmed call.
Inputs and candidate order use seeded random generators. Each trial
processes at least 262,144 inputs across repetitions. The per-call overhead
matters for short vectors. Time on other CPUs and under different cache
pressure can vary. All 4,860 codec rows measured zero allocated bytes.

## Projection

Run `julia --project=. -O3 -t1 benchmark/projection.jl` to compare a
first-class policy and separate mode arguments for every rounding mode
with `SatFinite`. The indexed trial supplies a different 16-bit sample per
element. The script uses 16,384 Float64 inputs and reuses a Valum buffer.
See [the design note](../docs/specs/design/projectionart.md) for the results.

## Four-bit unpacking

The AVX2 path uses SIMD.jl 3.7.2 to unpack eight codes per block. For signed
finite (4, 2) at 2,048 inputs the typed decoder took 0.0509 ns per element.
Checked decoding from UInt8 took 0.0566 ns and from UInt16 took 0.0573 ns.
The fused byte-code sums below use the same unpacking operation. Reproduce
these cases with `julia --project=. -O3 -t1 benchmark/codecs.jl 4p2sf`.

## Table access and materialization

`sparse_view` reads `decodedview(f)` and `sparse_table` reads the private
Float32 table for comparison. Both use every seventeenth code. Times are
normalized by input length, including skipped elements. For 2,048 inputs,
the median view/table time ratio across formats was 1.032. For 262,144
it was 1.005. The public full view protects the fixed mapping and returns
a Valum. The indexed view selects entries from that mapping.

For signed finite (4, 2), with 2,048 typed inputs, the measured costs were

| Work per input | ns |
|---|---:|
| Sum once directly from codes | 0.0613 |
| Decode into a reusable buffer and sum once | 0.0672 |
| Sum eight times directly from codes | 0.4845 |
| Decode once and sum the buffer eight times | 0.1704 |

The eight-pass rows include all eight reductions. At 2,048 inputs, decoding
once into a preallocated buffer was faster for 108 of 108 formats over eight
passes. For a single pass, the fused reduction was faster for 106 of 108.
Reuse a materialized buffer only while the selected codes remain unchanged.

## Encoding and conversion costs

The pair script measures a dependent decode/encode chain, three conversion
routes, and the cost of creating typed inputs. The identity pair is signed
extended (3, 1) to signed extended (3, 2). The embedding is signed finite
(4, 2) to signed extended (8, 4). The partial pair reverses that direction
using only the intersection. First-call time, compile time and allocated
bytes go to stderr. Only the two nonidentity mappings populated the cache.

For 2,048 signed finite (4, 2) values, encoding existing Valums took
0.0805 ns per element and checked Float32 encoding took 0.2082 ns.
The pair benchmark includes the cost of constructing Valums from Float32.

| Work per input | Check Float32 each pass (ns) | Construct Valums once and encode (ns) |
|---|---:|---:|
| One pass | 0.2085 | 1.6036 |
| Eight passes | 1.6735 | 2.1897 |

Use the raw boundary when conversion is the only reason to build a vector.
