```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# [Examples](@id examples)

Each example starts with its own format and is checked during the docs build.
Load the package first with `using Float3109s`.

## Inspect all four trait combinations

```jldoctest
julia> formats = [Binary(5, 2, s, d) for s in (SIGNED, UNSIGNED), d in (FINITE, EXTENDED)];

julia> all(f -> BitwidthOf(f) == 5 && PrecisionOf(f) == 2, formats)
true

julia> [is_signed(f) for f in formats]
2×2 Matrix{Bool}:
 1  1
 0  0

julia> [is_extended(f) for f in formats]
2×2 Matrix{Bool}:
 0  1
 0  1
```

## Store a collection of raw codes

```jldoctest
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> codes = UInt8[0x00, 0x01, 0x11, 0x1f];

julia> xs = [Datum(f, c) for c in codes];

julia> Float3109s.codepoint.(xs) == codes
true

julia> all(x -> Float3109s.FormatOf(x) === Float3109s.FormatOf(f), xs)
true
```

The collection stores raw patterns. No numerical ordering or decoded values are
implied by the sequence of codes.

## Use datums as dictionary keys

```jldoctest
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> counts = Dict(Datum(f, 0x11) => 3);

julia> counts[Datum(f, UInt16(0x11))]
3

julia> haskey(counts, Datum(Binary(5, 2, SIGNED, EXTENDED), 0x11))
false
```

## Reconstruct a format from datum metadata

```jldoctest
julia> original = Binary(4, 3, UNSIGNED, EXTENDED);

julia> x = Datum(original, 0x07);

julia> restored = Binary(Float3109s.FormatOf(typeof(x)));

julia> restored === original
true

julia> SignednessOf(typeof(x)) === Float3109s.UnsignedFormat
true
```
