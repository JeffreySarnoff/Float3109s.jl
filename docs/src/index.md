```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# Float3109s

Float3109s.jl provides binary format descriptions and raw code-point containers
for work on small floating-point formats. A format has four parameters: bitwidth,
significand precision, signedness, and domain.

```jldoctest
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> BitwidthOf(f), PrecisionOf(f), is_signed(f), is_finite(f)
(5, 2, true, true)

julia> x = Datum(f, 0x11);

julia> Float3109s.codepoint(x)
0x11
```

The package is in development. It currently validates format parameters, stores
raw `UInt8` and `UInt16` codes, and supports trait queries and structural equality.
Numeric encoding, decoding, rounding, and arithmetic are not implemented.
See [Implementation status](@ref status) for the current limits.

## Read the documentation

| Page | What it covers |
|:--|:--|
| [Getting started](@ref getting-started) | Install, construct a format, and store a code |
| [Concepts](@ref concepts) | The four parameters and the type/instance model |
| [Binary formats](@ref formats) | Constructors, validation, queries, and tag display |
| [Datums](@ref datums) | Raw storage, equality, and format identity |
| [Examples](@ref examples) | Complete recipes checked during the docs build |
| [Reference](@ref reference) | Every exported and public binding |
| [Implementation status](@ref status) | Supported behavior and present limits |
| [Developing and contributing](@ref developing) | Source layout, tests, and documentation builds |

## Relationship to AIFloats.jl

The organization of this manual follows the local AIFloats.jl documentation:
learn the model, try examples, consult the reference, then read developer notes.
The APIs differ. Here, `Binary(...)` returns a **format instance**, trait accessors
return **tag types or tag instances**, and `Datum(f, code)` stores a **raw code**.
Examples from AIFloats.jl that decode values, apply projections, or perform
arithmetic do not apply to this repository.
