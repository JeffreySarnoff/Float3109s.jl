```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# [Datums](@id datums)

## Store a raw unsigned code

[`Datum`](@ref) has a concrete format type and an unsigned carrier type as its
type parameters. Its single field stores the code. All three constructor forms
below produce the same datum:

```jldoctest datums
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> B = typeof(f);

julia> F = Float3109s.FormatOf(f);

julia> x = Datum(f, 0x11);

julia> Datum(F, 0x11) === x, Datum{B,UInt8}(0x11) === x
(true, true)

julia> Float3109s.codepoint(x) === UInt8(0x11)
true
```

`Datum(f, code)` and `Datum(F, code)` accept `UInt8` and `UInt16`. A decimal
literal such as `17` has type `Int` and needs an explicit conversion for these
convenience constructors. The stored code is not rounded or interpreted as a
floating-point number.

## Carrier width and format width are independent

The package does not validate that a code fits in `K` bits, or that the selected
carrier can store every code of the format. It also does not mask excess bits.

```jldoctest datums
julia> Float3109s.codepoint(Datum(f, 0xff))
0xff

julia> Float3109s.codepoint(Datum(f, UInt16(0x11)))
0x0011
```

For a checked boundary in an application, select a carrier wide enough for the
format and verify that each input code lies in `0 <= code < 2^K` before
construction. Such a check establishes the storage range only; it does not
supply missing decoding semantics.

## Equality and hashing

Equality is structural: the concrete format types must be identical and the
stored unsigned codes must compare equal. `isequal` follows the same rule, and
hashing combines the format type with the stored code. Carrier width alone does
not distinguish keys.

```jldoctest datums
julia> wide = Datum(f, UInt16(0x11));

julia> x == wide, isequal(x, wide), hash(x) == hash(wide)
(true, true, true)

julia> length(Set([x, wide]))
1

julia> other = Datum(Binary(5, 2, UNSIGNED, FINITE), 0x11);

julia> x == other
false
```

These comparisons do not decode numbers. No cross-format numerical comparison
is implemented. See [Implementation status](@ref status) before using datums as
numeric operands.
