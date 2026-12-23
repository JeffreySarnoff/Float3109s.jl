# Examples

## Decode a byte stream and reuse storage

```@example streams
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
codes = UInt8[0, 4, 5, 4]
values = Vector{Valum{typeof(f)}}(undef, length(codes))
decode!(values, codes)
@assert sum(valueof, values) == 3.5f0
@assert sum(codeof, encodedview(values)) === UInt64(13)
valueof.(values)
```

A preallocated Float32 vector is useful when the next operation requires
host numbers. The raw interface takes an explicit format.

```@example streams
host = similar(codes, Float32)
decode!(host, f, codes)
@assert encode!(similar(codes), f, host) == codes
host
```

## Change the format without a numerical buffer

```@example streams
g = Binary(8, 4, SIGNED, EXTENDED)
source = encode.(values)
dest = Vector{Datum{typeof(g)}}(undef, length(source))
transcode!(dest, source)
@assert dest == transcode.(Ref(g), source)
@assert valueof.(decodedview(dest)) == host
codeof.(dest)
```

## Handle invalid input

```@example streams
bad = UInt16[0, 4, 5, 256]
before = copy(values)
try
    decode!(values, bad)
catch err
    err isa DomainError || rethrow()
end
@assert values == before
valueof.(values)
```
