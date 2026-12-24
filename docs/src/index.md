# Float3109s.jl

Float3109s converts between small binary encodings and their exact numerical
values. The package implements signed and unsigned, finite and extended binary
formats with 3–8 bits and precision from 1 through one less than the width.

| Goal | Operation |
|---|---|
| Interpret an integer as a code | `Datum(f, c)` |
| Require an exact numerical member | `f(x)` |
| Round a number into a format | `f(x, Projection(RoundNearest, SatFinite))` |
| Get the corresponding code or number | `encode(v)` or `decode(d)` |
| Keep the representation and change format exactly | `transcode(g, x)` |
| Inspect every code in order | `decodedview(f)` |
| Fill a reusable output vector | `encode!`, `decode!` or `transcode!` |

Follow [Getting started](10-getting-started.md) for a complete example.
The [reference](95-reference.md) lists the public API. See
[Scope](50-status.md) for numerical limits.
