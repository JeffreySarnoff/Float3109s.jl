# Float3109s

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JeffreySarnoff.github.io/Float3109s.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JeffreySarnoff.github.io/Float3109s.jl/dev/)
[![Build Status](https://github.com/JeffreySarnoff/Float3109s.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JeffreySarnoff/Float3109s.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JeffreySarnoff/Float3109s.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JeffreySarnoff/Float3109s.jl)

Float3109s.jl describes binary floating-point formats using bitwidth,
significand precision, signedness, and domain. It currently provides validated
format instances, raw code-point storage, and metadata queries.

```julia
using Float3109s

f = Binary(5, 2, SIGNED, FINITE)
x = Datum(f, 0x11)

BitwidthOf(f), PrecisionOf(f)  # (5, 2)
is_signed(x), is_finite(x)    # (true, true)
Float3109s.codepoint(x)                 # 0x11, a raw UInt8 code
```

This package is in development. Encoding, decoding, and arithmetic are not yet
implemented; `Datum` stores raw codes without interpreting their numeric values.

Install from the repository with Julia 1.12.6 or a compatible later 1.x release:

```julia
using Pkg
Pkg.add(url="https://github.com/JeffreySarnoff/Float3109s.jl")
```

Read the [getting started guide](docs/src/10-getting-started.md),
[concepts](docs/src/20-concepts.md), [examples](docs/src/70-examples.md), and
[API reference](docs/src/95-reference.md). The
[developer guide](docs/src/91-developer.md) explains how to run tests and build
the documentation locally.
