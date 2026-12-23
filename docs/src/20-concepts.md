# Codes and numerical values

A format fixes the meaning of every possible code. Each code has exactly one
canonical numerical representative. One code denotes NaN. Both signs of
host zero map to positive zero. All host NaN payloads map to the same NaN
within a format.

| Representation | Field | Construction | Extraction |
|---|---|---|---|
| `Datum{F}` | `UInt8` | `Datum(f, c)` | `codeof(d)` |
| `Valum{F}` | `Float32` | `Valum(f, x)` or `f(x)` | `valueof(v)` |

`F = typeof(f)` is shared by the two representations. `BinaryValue{F}` is
their union for dispatch. Choose a concrete representation for storage.
A vector of Datums uses one byte per element even for a three-bit format.

The exact round trips are `encode(decode(d)) === d` and
`decode(encode(v)) === v`. A projection can change the input number.
[Projection](46-projection.md) explains how to choose the two policies.
