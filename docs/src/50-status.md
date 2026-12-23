```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# [Implementation status](@id status)

This page describes the current source tree. It does not claim standards
conformance or the behavior of the separate AIFloats.jl implementation.

| Area | Current behavior |
|:--|:--|
| Format construction | Validated zero-field `Binary` instances; abstract `BinaryFormat` descriptions |
| Parameter storage | `Int16` bitwidth and precision in validated formats |
| Signedness and domain | Two tag types per trait, singleton tags, predicates, Unicode display |
| Metadata queries | Bitwidth, precision, signedness, domain, and format identity on types and instances |
| Datum storage | One raw `UInt8` or `UInt16` code per datum |
| Datum equality and hashing | Concrete format identity plus stored code; carrier width may differ |
| Numeric encoding and decoding | Not implemented |
| Arithmetic, rounding, and saturation | Not implemented |
| Numerical classification and ordering | Not implemented |
| Packed arrays and shared-scale blocks | Not implemented |
| Generated format aliases | Not implemented |

## Current limits

- `Binary` validates the parameters independently of datum storage. It permits
  widths greater than 16, while `Datum` only offers 8-bit and 16-bit carriers.
- Datum construction does not reject codes above the format's bitwidth and does
  not verify carrier capacity.
- `is_finite` is a format-domain query. It does not inspect a raw code, and it is
  separate from Base's `isfinite` numeric predicate.
- A datum's `AbstractFloat` ancestry does not supply the missing numeric methods.
- Loading the module currently runs and prints a small demonstration in
  `src/Float3109s.jl`.

The [reference](@ref reference) describes the supported interface; the
[developer guide](@ref developing) maps it to source and tests.
