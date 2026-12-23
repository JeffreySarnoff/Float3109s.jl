```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# [Concepts](@id concepts)

## The four format parameters

A concrete format has the shape `Binary{K,P,S,D}`.

| Parameter | Meaning | Representation |
|:--|:--|:--|
| `K` | Total bitwidth of the described format | `Int16` value |
| `P` | Significand precision, counting the implicit leading bit | `Int16` value |
| `S` | Signed or unsigned | A concrete signedness tag type |
| `D` | Finite or extended domain | A concrete domain tag type |

`SIGNED` describes a format with negative values; `UNSIGNED` describes a format
for nonnegative values. `FINITE` names a domain without infinities and `EXTENDED`
a domain with infinities. These tags record intent: the package does not yet
provide code-point semantics or special-value predicates.

The constructor enforces `K > 2` and `P > 0`. Signed formats require `P < K`;
unsigned formats allow `P <= K`. These checks apply to both domain choices.
There is no constructor limit of 8 or 16 on the described bitwidth; those are the
two supported **storage carrier** widths, a separate concern.

## Format types, format instances, and datums

Use distinct names for each layer:

```jldoctest concepts
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> B = typeof(f);

julia> F = Float3109s.FormatOf(f);

julia> x = Datum(f, 0x11);

julia> T = typeof(x);

julia> B <: F, F <: BinaryFormat, T <: AbstractDatum{B}
(true, true, true)

julia> B() === f, Binary(F) === f
(true, true)
```

| Name | Meaning | Construction |
|:--|:--|:--|
| `F` | Parameterized abstract format type | `BinaryFormat(K, P, S, D)` or `Float3109s.FormatOf(f)` |
| `B` | Concrete format type | `typeof(f)` |
| `f` | Zero-field format instance | `Binary(k, p, SIGNED, FINITE)` |
| `T` | Concrete datum type | `Datum{B,UInt8}` or `typeof(x)` |
| `x` | Datum containing a raw code | `Datum(f, 0x11)` |

`AbstractDatum` is a subtype of `AbstractFloat`, but this version supplies storage
and metadata rather than a complete numeric interface.

## Queries preserve the layer

`BitwidthOf` and `PrecisionOf` return parameter values. The predicates return
`Bool`. `SignednessOf` and `DomainOf` return tag types for type arguments and tag
instances for instance arguments.

```jldoctest concepts
julia> SignednessOf(B) === Float3109s.SignedFormat, SignednessOf(f) === SIGNED
(true, true)

julia> DomainOf(T) === Float3109s.FiniteFormat, DomainOf(x) === FINITE
(true, true)
```

`FormatOf` has a deliberate distinction: a format type is returned unchanged,
while a format instance or a datum yields the abstract format supertype.

```jldoctest concepts
julia> Float3109s.FormatOf(B) === B
true

julia> Float3109s.FormatOf(T) === F, Float3109s.FormatOf(x) === F
(true, true)
```
