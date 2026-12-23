```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# [Binary formats](@id formats)

## Construct with tags or tag types

The convenience constructor accepts either both tag instances or both tag types.
Integers are converted to `Int16` before parameter validation.

```jldoctest formats
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> Binary(5, 2, Float3109s.SignedFormat, Float3109s.FiniteFormat) === f
true

julia> Binary(Int32(5), Int8(2), SIGNED, FINITE) === f
true

julia> typeof(BitwidthOf(f)) === Int16
true
```

The explicit type spelling requires `Int16` parameters already:

```jldoctest formats
julia> B = Binary{Int16(5),Int16(2),Float3109s.SignedFormat,Float3109s.FiniteFormat};

julia> B() === f
true
```

## Abstract format descriptions

[`BinaryFormat`](@ref) constructs an abstract type, without checking numeric
bounds or converting the integer parameters. `Binary(F)` constructs a validated,
normalized instance from it. The raw abstract type can therefore have a different
parameter representation from the instance's abstract supertype.

```jldoctest formats
julia> F = BinaryFormat(5, 2, Float3109s.SignedFormat, Float3109s.FiniteFormat);

julia> isabstracttype(F), Binary(F) === f
(true, true)

julia> typeof(BitwidthOf(F)) === Int, typeof(BitwidthOf(Binary(F))) === Int16
(true, true)
```

## Validation

| Condition | Result |
|:--|:--|
| `K <= 2` | `ArgumentError` |
| `P <= 0` | `ArgumentError` |
| Signed format with `P >= K` | `ArgumentError` |
| Unsigned format with `P > K` | `ArgumentError` |
| Direct `Binary{K,P,S,D}()` with non-`Int16` numeric parameters | `ArgumentError` |
| Nonconcrete signedness or domain tags | Rejected |
| Convenience constructor integer outside `Int16` range | `InexactError` |

```jldoctest formats
julia> Binary(3, 3, UNSIGNED, FINITE) isa Binary
true

julia> Binary(3, 3, SIGNED, FINITE)
ERROR: ArgumentError: P (3) must be less than K (3) for signed formats
[...]
```

## Tag display

Tag types and tag instances have distinct Unicode display glyphs. The format
itself uses Julia's default struct display.

| Trait | Type glyph | Instance glyph | Exported instance |
|:--|:--|:--|:--|
| Unsigned | `𝙐` | `𝘜` | `UNSIGNED` |
| Signed | `𝙎` | `𝘚` | `SIGNED` |
| Finite | `𝙁` | `𝘍` | `FINITE` |
| Extended | `𝙀` | `𝘌` | `EXTENDED` |

```jldoctest formats
julia> string(Float3109s.SignedFormat), string(SIGNED)
("𝙎", "𝘚")

julia> string(Float3109s.ExtendedFormat), string(EXTENDED)
("𝙀", "𝘌")
```

Prefer predicates such as `is_signed(f)` for logic; display strings are for
reading. `is_finite(f)` queries the domain tag, not the numerical finiteness of a
particular code point.
