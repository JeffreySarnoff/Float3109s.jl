```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# [Reference](@id reference)

Every exported binding and every binding declared `public` is listed here.
Exported names are available after `using Float3109s`. Names declared only
`public` need the `Float3109s.` prefix. The docs build checks that every public
binding has a docstring; Documenter checks that those docstrings appear here.

## Formats

```@docs
BinaryFormat
Binary
```

## Datums

```@docs
AbstractDatum
Datum
codepoint
```

## Queries

```@docs
BitwidthOf
PrecisionOf
SignednessOf
DomainOf
Float3109s.FormatOf
is_unsigned
is_signed
is_finite
is_extended
```

## Exported tags

```@docs
UNSIGNED
SIGNED
FINITE
EXTENDED
```

## Public tag types and unions

```@docs
Float3109s.UnsignedFormat
Float3109s.SignedFormat
Float3109s.Signedness
Float3109s.FiniteFormat
Float3109s.ExtendedFormat
Float3109s.Domain
```

## Index

```@index
Pages = ["95-reference.md"]
```
