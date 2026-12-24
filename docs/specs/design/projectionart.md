# Projection as an ordered pair in Julia

**Implemented design · Julia 1.14.0-rc1 · Float3109s.jl**

A `Projection` is a reusable specification of **how to round, then how to
saturate**. It carries no target format. The same object can be passed to
a kernel, stored in a parameterized struct, called directly or broadcast
over host values. Its result is always a canonical `Valum` in the chosen
binary format.

The numerical authority is the local [P3109/D1 draft](../latest.pdf).
Section 4.2 defines the pair, §§4.7.3–4.7.5 define its evaluation,
§4.14 specifies its queries and §5.3 specifies indexed random samples.
The package supports the 108 byte-codec formats, Float32 and Float64
inputs, and stochastic widths from 0 through **16 bits**. The width cap
is a package design choice. The draft is unapproved.

## Interface by example

```julia
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
p = Projection(RoundNearest, SatFinite)

@assert p isa Projection
@assert roundof(p) === RoundNearest && satof(p) === SatFinite
@assert p(f, 1.25) === f(1.25, p) === project(f, 1.25, p) === f(1.0)
@assert f(1.25, RoundNearest, SatFinite) === p(f, 1.25)
@assert project(typeof(f), 1.25, p) === p(f, 1.25)
@assert f.([1.125, 1.375], p) == [f(1.0), f(1.5)]
```

In signed finite (4, 2), codes 4 and 5 represent 1 and 1.5. The midpoint
1.25 selects the even code 4. Exact construction `f(1.25)` still raises
`DomainError`. Use `encode(p(f, x))` when the consumer needs a code.

## Implementation plan and review

| Step | Decision after review | Evidence |
| --- | --- | --- |
| Model the pair | Export one abstract type, a checked public constructor and two queries. Keep the concrete representation private. | Inference and zero-size checks for every deterministic pair |
| Preserve exact calls | Route both policy arguments through the pair. Leave the one-argument membership path alone. | Existing exact codec tests and projection regression tests |
| Implement the three stochastic rules | Compare against exact thresholds with a widened scale. Keep random bits in fields. | Independent integer formulas at ties and their neighbors |
| Support sequences | Select a scalar policy with `p[i]`. Validate each live sample when selected. | Mutation, range and bounds tests |
| Control cost | Inline the common scalar path. Measure both forms using the same inputs and destination. | [Reproducible benchmark](../../../benchmark/projection.jl) |

### Representation and specialization

```text
Projection                                  abstract interface
  └─ _Projection{R,S}                       immutable implementation
       ├─ rounding::R                       roundof(p)
       │    ├─ Julia RoundingMode singleton
       │    └─ _Stochastic{V,T}             V = :A, :B or :C
       │         ├─ n::UInt8                0 … 16
       │         └─ bits::T                 UInt16 or a live integer vector
       └─ saturation::S                     satof(p)
```

`Projection(r, s)` accepts the supported rounding modes in the first
position and the three saturation singletons in the second. The factory
returns an immutable subtype. Julia dispatch sees both concrete field
types. A deterministic pair has zero payload bytes. Use a field such as
`policy::P` in `struct Kernel{P<:Projection}` to retain that information
inside another object.

A constant such as `const NearestFinite = Projection(RoundNearest, SatFinite)`
can express an application default. The package keeps the choice explicit.
Eighteen named deterministic constants would duplicate the constructor.
A stochastic variant also requires a width and a sample. Keeping both as
data lets different draws and widths use the same scalar specialization.
The variant alone determines which threshold rule to compile.

## Evaluation order

```text
  x, precision, bias ──► round to precision ──► rounded value
                              ▲                      │
  roundof(p) ─────────────────┴─────────────┐        │
                                           ▼        ▼
  satof(p), format limits ──────────────► saturate and select code
                                                     │
                                                     ▼
                                              decode to Valum
```

The saturation step also needs the rounding direction. For example, in
signed extended (4, 2) the largest finite value is 2. At 4.0, `SatNone`
with `RoundDown` returns 2 and with `RoundNearest` returns positive
infinity. Clamping first would erase the distinction.

For finite nonzero magnitude `a`, precision `P` and bias `B`, compute
`e = max(exponent(a), 1-B)` and `z = ldexp(a, P-1-e)` in Float64.
Let `j = floor(z)`, `r = z-j` and `m = (e+B-1) * 2^(P-1) + j`.
A rounding mode increments `m` by zero or one. The integer index carries
across exponent changes and handles the precision-one parity rule.
No host-format rounded intermediate is needed. NaN and zero select their
canonical codes. Infinite inputs bypass rounding. A rounded zero always
returns positive zero before checking the lower unsigned bound.

### Scalar implementation

For normal target magnitudes, the kernel obtains `e` from the Float64
exponent field and sets the exponent to `P-1` while retaining the fraction.
For smaller inputs it multiplies by the fixed power `2^(P+B-2)`. This
branch also covers every nonzero Float64 subnormal. Both paths evaluate
the same scaling equation without a variable-exponent library call.

The scaled magnitude is below `2^P ≤ 128`. Converting its integer part
with `unsafe_trunc` is safe after the finite and format checks, including
a possible carry to 128 on rounding. With `P > 1` the index offset is
even, so `round(z)` resolves nearest-even directly. Precision one needs
the parity of the full index. The saturation singleton selects the
overflow rule by dispatch. All call forms use this kernel.

### All nine rounding choices

| Draft mode | Julia argument | When to increase the magnitude |
| --- | --- | --- |
| NearestTiesToEven | `RoundNearest` | Above half, or at half with odd `m` |
| NearestTiesToAway | `RoundNearestTiesAway` | At or above half |
| TowardPositive | `RoundUp` | Positive input and nonzero remainder |
| TowardNegative | `RoundDown` | Negative input and nonzero remainder |
| TowardZero | `RoundToZero` | Never |
| ToOdd | `RoundToOdd` | Nonzero remainder and even `m` |
| StochasticA | `StochasticA(N, R)` | `u ≥ t` |
| StochasticB | `StochasticB(N, R)` | `u ≥ t - 0.5` |
| StochasticC | `StochasticC(N, R)` | `u > t - 0.5`, or equality with even `t` |

### Deriving the stochastic thresholds

Set `M = 2^N`, `u = r*M` and `t = M-R`, with `0 ≤ R < M`.
The A decision compares `floor(u)` to integer `t`, so comparing `u`
directly suffices. B tests `floor(2u) ≥ 2t-1`, equivalent to the
inclusive half-step threshold. C rounds `u` to nearest with ties to
even. Exactly at the boundary between `t-1` and `t`, it selects `t`
only when `t` is even. This parity is independent of the grid index `m`.

The C kernel evaluates `round(u) ≥ Float64(t)` directly.
The implementation forms `1 << N` in Julia `Int`. At 16 bits the scale
is 65,536, one beyond the UInt16 range. Every threshold is an integer
or half-integer of magnitude at most 65,536. Multiplication by the scale
is an exact binary shift for `0 ≤ r < 1`. The kernel needs neither a
floating-point random variate nor a wide arithmetic fallback.

For signed finite (4, 2), take `N = 2`. These cases distinguish the rules.

| Input | R | u | t | A | B | C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.0625 | 3 | 0.5 | 1 | 1 | 1.5 | 1 |
| 1.1875 | 2 | 1.5 | 2 | 1 | 1.5 | 1.5 |
| 1.125 | 3 | 1 | 1 | 1.5 | 1.5 | 1.5 |

### All three saturation choices

Every rounding row combines with every saturation row, giving 27 families.
Keep in-range results unchanged. Outside the finite interval use the following rules.

| Mode | Finite rounded result outside the interval | Infinite input |
| --- | --- | --- |
| `SatFinite` | Clamp | Clamp |
| `SatPropagate` | Clamp | Preserve if supported, otherwise clamp |
| `SatNone` | Clamp for an inward directed mode, otherwise use the exceptional result | Use the exceptional result |

Inward means toward zero, down at the high end or up at the low end.
The exceptional result is infinity of the requested sign when available,
otherwise NaN. Negative infinity is unavailable in unsigned formats.
Stochastic modes never qualify as inward directed modes.

## Ownership and reproducibility

```julia
samples = UInt16[0, 3]
q = Projection(StochasticA(2, samples), SatFinite)
xs = [1.125, 1.125]
ys = [q[i](f, xs[i]) for i in eachindex(xs, samples)]
@assert ys == [f(1.0), f(1.5)]
@assert p[2] === p
```

A scalar stochastic policy reuses one supplied integer on every call,
including broadcast. A vector policy borrows its samples. Each `q[i]`
checks the current integer before narrowing to UInt16 and returns an
independent scalar pair. A deterministic policy indexes to itself.
An unindexed vector policy applied to one number raises `ArgumentError`.
Vector indexing preserves bounds errors. Invalid widths and samples raise
`DomainError`. Width zero admits only sample zero.

Select samples by output index for reproducible parallel evaluation.
Callers own random generation and sample quality. Keep the vector stable
during concurrent reads. The package supplies the indexed policy semantics
from §5.3. General block operators and random number generation remain
outside this interface.

## Measurement and verification

Run from the repository root. On Linux, prefix the benchmark command with `taskset -c 2` to reproduce the CPU affinity used here.

```sh
julia --project=. -t4 test/runtests.jl
julia --project=. examples/projection.jl
julia --project=. -O3 -t1 benchmark/projection.jl
```

The benchmark projects 16,384 Float64 inputs from −3.25 to 3.25 into a
reused signed finite (4, 2) Valum vector. Each result is the median of nine
warmed trials of 32 passes. The local run used Julia 1.14.0-rc1, LLVM 23.1.4,
one thread pinned to logical CPU 2 and a Raptor Lake target. Timings describe this workload only.

| Policy with SatFinite | Pair call, ns/input | Separate modes, ns/input | Warmed allocation per call |
| --- | ---: | ---: | ---: |
| Nearest even | 1.682 | 1.637 | 0 bytes |
| Nearest ties away | 1.901 | 1.901 | 0 bytes |
| Toward positive | 2.212 | 2.217 | 0 bytes |
| Toward negative | 2.348 | 2.345 | 0 bytes |
| Toward zero | 1.610 | 1.634 | 0 bytes |
| To odd | 2.037 | 2.038 | 0 bytes |
| A | 1.924 | 1.918 | 0 bytes |
| B | 1.965 | 1.933 | 0 bytes |
| C | 2.041 | 2.019 | 0 bytes |
| B, indexed samples | 2.264 | — | 0 bytes |

Both scalar spellings share the same implementation. The stochastic
scalar trials use 16 bits with sample 32,767. The indexed row includes
selecting and checking each sample. It excludes generating the sequence.

[Deterministic tests](../../../test/projection.jl) cover midpoint neighbors,
extremes and double rounding. [Pair tests](../../../test/projection_pair.jl)
use exact rational arithmetic for the stochastic oracle, enumerate every
sample and interior half-step through five bits, and probe boundary samples
through 16 bits. A second pass checks all 393,213 variant, width and sample
combinations at the decision threshold and its in-domain Float64 neighbors.
They check the three variants with all saturation modes
on all 108 grids. The [mode definitions](../../../src/projection/modes.jl),
[thresholds](../../../src/projection/stochastic.jl) and
[shared kernel](../../../src/projection/project.jl) are the implementation
points for a future change.
