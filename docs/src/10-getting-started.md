```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# [Getting started](@id getting-started)

## Install

Use Julia 1.12.6 or a compatible later 1.x release, as required by `Project.toml`.
To install directly from the repository:

```julia
using Pkg
Pkg.add(url="https://github.com/JeffreySarnoff/Float3109s.jl")
using Float3109s
```

To work with a local checkout, activate it from its root:

```sh
julia --project=.
```

Then run `using Float3109s`. The module currently prints a small format demo on
its first load or precompilation; it is an illustration, not a test result.

## Describe a format

[`Binary`](@ref) takes total bitwidth, significand precision, signedness, and
domain. The result is a zero-field instance whose type carries the parameters.

```jldoctest started
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> f isa Binary
true

julia> BitwidthOf(f), PrecisionOf(f)
(5, 2)

julia> SignednessOf(f) === SIGNED, DomainOf(f) === FINITE
(true, true)

julia> is_unsigned(f), is_signed(f), is_finite(f), is_extended(f)
(false, true, true, false)
```

## Store a code point

[`Datum`](@ref) associates a format with an unsigned raw code. `0x11` is a Julia
`UInt8` literal. No numeric interpretation is assigned to it by this package.

```jldoctest started
julia> x = Datum(f, 0x11);

julia> Float3109s.codepoint(x)
0x11

julia> typeof(Float3109s.codepoint(x)) === UInt8
true

julia> BitwidthOf(x), PrecisionOf(x), is_signed(x)
(5, 2, true)
```

`codepoint` is exported by this package. These examples qualify it as
`Float3109s.codepoint` to avoid a name collision in Julia versions that also
export `Base.codepoint`.

Use `UInt16(0x11)` when you want a 16-bit carrier. The constructor does not choose
or widen the carrier automatically.

## Query types as well as instances

Queries also accept `typeof(f)` and `typeof(x)`. The signedness and domain
accessors return tag **types** for type arguments, and tag **instances** for
instance arguments.

```jldoctest started
julia> SignednessOf(typeof(x)) === Float3109s.SignedFormat
true

julia> DomainOf(typeof(x)) === Float3109s.FiniteFormat
true

julia> Float3109s.FormatOf(x) === Float3109s.FormatOf(f)
true
```

[`Float3109s.FormatOf`](@ref) is public but not exported, so qualify its name.
Read [Concepts](@ref concepts) for how format types and datum types fit together.
