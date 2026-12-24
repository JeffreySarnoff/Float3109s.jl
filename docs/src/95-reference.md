```@meta
CurrentModule = Float3109s
DocTestSetup = :(using Float3109s)
```

# API reference

## Formats and queries

```@docs
BinaryFormat
Binary
SIGNED
UNSIGNED
FINITE
EXTENDED
formatof
bitwidth
precisionof
signedness
domain
is_signed
is_unsigned
is_finite
is_extended
```

The tag types are public with the `Float3109s.` prefix.

```@docs
SignedFormat
UnsignedFormat
FiniteFormat
ExtendedFormat
```

## Representations

```@docs
Datum
Valum
BinaryValue
codeof
valueof
sameformat
samedatum
```

## Exact conversions and views

```@docs
encode
decode
encode!
decode!
encodedview
decodedview
transcode
transcode!
```

## Projection

```@docs
Projection
roundof
satof
project
RoundToOdd
StochasticA
StochasticB
StochasticC
SaturationMode
SatFinite
SatPropagate
SatNone
```
