# Exact conversion and tables

`encode(f, x)` checks membership and returns a Datum. `decode(f, c)` checks
the integer in its original width and returns a Valum. `encode(v)` and
`decode(d)` can skip these checks because their inputs already belong to
the format. The scalar numerical inputs are Float32 and Float64. A Float64
must survive conversion to Float32 exactly, apart from NaN canonicalization.

## A fixed table and a sequence of lookups

`decodedview(f)` is read-only access to the precomputed mapping. Entry
`Int(c)+1` always represents code `c`. No output buffer is filled.
`decodedview(f, codes)` selects entries in the order of the caller's codes,
including repetitions. Only the selection can change.

```@example lookup
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
table = decodedview(f)
codes = UInt8[4, 4, 5]
selected = decodedview(f, codes)
snapshot = collect(selected)
codes[1] = 5
@assert selected[1] === table[6] === f(1.5)
@assert snapshot[1] === table[5] === f(1.0)
valueof.(selected)
```

Use `decodedview(datums)` for typed codes. The reverse direction is
`encodedview(f, values)` for raw Float32 or `encodedview(valums)` for typed
values. Reads follow source edits and resizing. Invalid raw entries raise
`DomainError` when consumed. `copy` and `collect` return independent typed
vectors. Inverse views on typed data can read the original vector directly.

## Choosing a buffer

| Call | Source | Destination |
|---|---|---|
| `encode!(ds, xs)` | same-format Valums or Float32 | Datums |
| `decode!(vs, cs)` | same-format Datums or UInt8/UInt16 | Valums |
| `encode!(cs, f, xs)` | Float32 | UInt8/UInt16 |
| `decode!(xs, f, cs)` | UInt8/UInt16 | Float32 |
| `transcode!(out, src)` | Datums or Valums | same representation in the target |
| `transcode!(out, g, f, cs)` | raw codes in `f` | raw codes in `g` |

Use disjoint, equally long Julia vectors with concrete element types.
Length mismatch raises `DimensionMismatch` and overlapping buffers raise
`ArgumentError`. Conversion validates raw inputs and exact representability
before writing. On `DomainError` the destination is unchanged. On success
the call overwrites the destination and returns it. Use initialized sources
constructed through the API. Never forge typed data with `reinterpret` or
consume uninitialized storage.

`transcode(g, v)` and `transcode(g, d)` preserve the number exactly.
To allow rounding, use `project(g, valueof(v), p)` with a [Projection](46-projection.md) `p`.
`encode!(ds, decodedview(src))` can copy or change codes directly.
`decode!(vs, encodedview(src))` can copy same-format Valums directly.

## Reductions

For a single pass, `sum(valueof, decodedview(ds))` avoids a destination.
It accumulates in Float32 and can reorder additions, so final bits can
differ from a materialized sum. `sum(codeof, encodedview(vs))` sums bytes
into UInt64. Use `init` or `dims` as with Julia's mapped `sum`.
For repeated full passes over unchanged codes, benchmark decoding once
and reusing the result. See [Examples](70-examples.md).
