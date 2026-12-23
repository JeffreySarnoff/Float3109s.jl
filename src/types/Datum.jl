export AbstractDatum, Datum,
    codepoint,
    BitwidthOf, PrecisionOf, SignednessOf, DomainOf,
    is_unsigned, is_signed, is_finite, is_extended

public FormatOf


"""
    AbstractDatum{F<:Binary} <: AbstractFloat

Abstract supertype for datums whose format is the concrete `Binary` type `F`.
Format queries accept both datum types and instances. The `AbstractFloat`
supertype does not imply that numeric conversion or arithmetic is implemented.
"""
abstract type AbstractDatum{F<:Binary} <: AbstractFloat end

BitwidthOf(::Type{<:AbstractDatum{F}}) where {F} = BitwidthOf(F)
PrecisionOf(::Type{<:AbstractDatum{F}}) where {F} = PrecisionOf(F)
SignednessOf(::Type{<:AbstractDatum{F}}) where {F} = SignednessOf(F)
DomainOf(::Type{<:AbstractDatum{F}}) where {F} = DomainOf(F)

is_unsigned(::Type{<:AbstractDatum{F}}) where {F} = is_unsigned(F)
is_signed(::Type{<:AbstractDatum{F}}) where {F} = is_signed(F)
is_finite(::Type{<:AbstractDatum{F}}) where {F} = is_finite(F)
is_extended(::Type{<:AbstractDatum{F}}) where {F} = is_extended(F)

BitwidthOf(::AbstractDatum{F}) where {F} = BitwidthOf(F)
PrecisionOf(::AbstractDatum{F}) where {F} = PrecisionOf(F)
SignednessOf(::AbstractDatum{F}) where {F} = SignednessOf(F)()
DomainOf(::AbstractDatum{F}) where {F} = DomainOf(F)()

is_unsigned(::AbstractDatum{F}) where {F} = is_unsigned(F)
is_signed(::AbstractDatum{F}) where {F} = is_signed(F)
is_finite(::AbstractDatum{F}) where {F} = is_finite(F)
is_extended(::AbstractDatum{F}) where {F} = is_extended(F)

"""
    Datum(f::Binary, code::Union{UInt8,UInt16})
    Datum(T::Type{<:BinaryFormat}, code::Union{UInt8,UInt16})
    Datum{F,U}(code)

Store a raw unsigned code point with a binary format. `F` is a concrete
`Binary` type and `U` is `UInt8` or `UInt16`. The type-based convenience
constructor validates the format by constructing `Binary(T)`.

The code is stored unchanged: it is not a numeric value to round or encode.
No check ensures that it fits the format's bitwidth or that its carrier can
hold every code of that format. Decoding and arithmetic are not implemented.

Equality and `isequal` require identical format types and equal stored codes.
The carrier type may differ; hashing follows the same rule.

```jldoctest
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> x = Datum(f, 0x11);

julia> Float3109s.codepoint(x) === UInt8(0x11)
true
```
"""
struct Datum{ F<:Binary, U<:UIntDatum } <: AbstractDatum{F}
    code::U
end

Datum(f::Binary, code::UIntDatum) = Datum{typeof(f), typeof(code)}(code)

function Datum(T::Type{<:BinaryFormat}, code::UIntDatum)
    Datum(Binary(T), code)
end

"""
    codepoint(x::Datum)

Return the raw stored code, preserving its `UInt8` or `UInt16` carrier type.
This accessor does not decode the code into a numeric value.
"""
codepoint(@nospecialize x::Datum) = x.code

@inline function Base.:(==)(x::Datum{F}, y::Datum{G}) where {F,G}
    return F === G && x.code == y.code
end

@inline function Base.isequal(x::Datum{F}, y::Datum{G}) where {F,G}
    return F === G && isequal(x.code, y.code)
end

@inline function Base.hash(x::Datum{F}, h::UInt) where {F}
    return hash(x.code, hash(F, h))
end

FormatOf(::Type{<:AbstractDatum{F}}) where {F} = supertype(F)
FormatOf(::AbstractDatum{F}) where {F} = supertype(F)

#=
julia> sf52x11 = Datum{sf52type, UInt8}( 0x11 )
Datum{Binary{5, 2, 𝙎, 𝙁}, UInt8}(0x11)
=#
