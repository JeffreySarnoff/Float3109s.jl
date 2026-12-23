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

## Table access and materialization

`sparse_view` reads `decodedview(f)` and `sparse_table` reads the private
Float32 table for comparison. Both use every seventeenth code. Times are
normalized by input length, including skipped elements. For 2,048 inputs,
the median view/table time ratio across formats was 1.027. For 262,144
it was 1.005. The public full view protects the fixed mapping and returns
a Valum. The indexed view selects entries from that mapping.

For signed finite (4, 2), with 2,048 typed inputs, the measured costs were

| Work per input | ns |
|---|---:|
| Sum once directly from codes | 0.0681 |
| Decode into a reusable buffer and sum once | 0.0834 |
| Sum eight times directly from codes | 0.5420 |
| Decode once and sum the buffer eight times | 0.1881 |

The eight-pass rows include all eight reductions. The preallocated
snapshot won all 108 eight-pass comparisons at 2,048 inputs. The fused
reduction won 105 of 108 single-pass comparisons at this length. Reuse
a materialized buffer only while the selected codes remain unchanged.

## Encoding and conversion costs

The pair script measures a dependent decode/encode chain, three conversion
routes, and the cost of creating typed inputs. The identity pair is signed
extended (3, 1) to signed extended (3, 2). The embedding is signed finite
(4, 2) to signed extended (8, 4). The partial pair reverses that direction
using only the intersection. First-call time, compile time and allocated
bytes go to stderr. Only the two nonidentity mappings populated the cache.
Each first use allocated 576 bytes including the 512-byte mapping payload.
The warmed conversion calls allocated zero bytes.

For 2,048 signed finite (4, 2) values, already typed encoding took 0.0785 ns
per element and checked Float32 encoding took 0.2080 ns. Creating a new
Valum vector from raw Float32 and then encoding cost 1.6425 ns per input
in the pair run. Even eight checked passes were cheaper than constructing
that vector and encoding eight times (1.6706 vs 2.2164 ns per input).
Use the raw boundary when conversion is the only reason to build a vector.

## Interpreting the comparison

[Per-case comparison](comparison.csv) pairs the current measurements with
the pre-change working tree using the same generated inputs, loop and
seed in separate processes. Positive changes mean slower execution.
The trusted encoding baseline skipped input checks. The numerical baseline
used Float32 directly. The raw UInt8 and UInt16 operations both validate.
The measurements include machine noise and compilation is excluded.

| Median current/baseline time | 33 | 2,048 | 262,144 |
|---|---:|---:|---:|
| Encode UInt8 | 1.022 | 1.000 | 1.002 |
| Encode UInt16 | 1.023 | 1.000 | 1.001 |
| Decode UInt8 | 0.999 | 0.999 | 0.996 |
| Decode UInt16 | 1.000 | 1.000 | 0.987 |
| Encode typed | 0.965 | 0.997 | 1.000 |
| Decode typed | 0.787 | 0.970 | 0.946 |

The 1.75% comparison threshold was exceeded in 277 of 1,944 individual
encode/decode rows. Some large differences varied across fresh processes.
For example, the 2,048-element `3p2sf` UInt16 decode ratio was 1.524,
then 1.002 and 0.526. Short checked encodes were more consistently slower.
The 33-element `4p2sf` UInt8 encode ratio was 1.008, then 1.037 and 1.029.
Large snapshot sums also varied. The `8p1sf` sum at 262,144 entries was
15–31% slower across those runs. These results do not establish a uniform
per-case speed guarantee.

The codec kernels use byte shuffles from 16 inputs for widths 3 and 4,
except signed finite (4, 1) and (4, 3). Decode uses register lookups for
widths 3 and 4 and selected width-5 cases. Other kernels use arithmetic
or direct lookup. `encoding-layouts.csv` supplies hash layout data keyed
by width, precision, signedness and domain. The other raw CSV files are
retained measurement inputs for evaluating kernel choices.
