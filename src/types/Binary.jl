export BinaryFormat, Binary,
    BitwidthOf, PrecisionOf, SignednessOf, DomainOf,
    is_unsigned, is_signed, is_finite, is_extended

public FormatOf

"""
    BinaryFormat{K,P,S,D}
    BinaryFormat(K::Integer, P::Integer, S::Type, D::Type)

Abstract supertype of binary format descriptions. `K` is the total bitwidth,
`P` is the significand precision, and `S` and `D` are signedness and domain tag
types. The function form returns a parameterized abstract type; it does not
validate the parameter bounds or normalize integers to `Int16`.
Use [`Binary`](@ref) to construct a validated format instance.
"""
abstract type BinaryFormat{K, P, Σ<:Signedness, Δ<:Domain} end

function BinaryFormat(K::Integer, P::Integer, ::Type{S}, ::Type{D}) where {
    S<:Signedness, D<:Domain
}
    BinaryFormat{K, P, S, D}
end

"""
    BitwidthOf(x)

Return the bitwidth parameter of a binary format or datum, supplied as a type
or an instance. Validated formats store this parameter as `Int16`.
"""
BitwidthOf(::Type{<:BinaryFormat{K}}) where {K} = K
"""
    PrecisionOf(x)

Return the significand precision parameter of a binary format or datum,
supplied as a type or an instance. Precision counts the implicit leading bit.
Validated formats store this parameter as `Int16`.
"""
PrecisionOf(::Type{<:BinaryFormat{K,P}}) where {K,P} = P
SignednessOf(::Type{<:BinaryFormat{K,P,S}}) where {K,P,S} = S
DomainOf(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} = D

is_unsigned(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_unsigned(S)
is_signed(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_signed(S)
is_finite(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_finite(D)
is_extended(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_extended(D)

BitwidthOf(::BinaryFormat{K}) where {K} = K
PrecisionOf(::BinaryFormat{K,P}) where {K,P} = P
SignednessOf(::BinaryFormat{K,P,S}) where {K,P,S} = S()
DomainOf(::BinaryFormat{K,P,S,D}) where {K,P,S,D} = D()

is_unsigned(::BinaryFormat{K,P,S,D}) where {K,P,S,D} =
    is_unsigned(S)
is_signed(::BinaryFormat{K,P,S,D}) where {K,P,S,D} =
    is_signed(S)
is_finite(::BinaryFormat{K,P,S,D}) where {K,P,S,D} =
    is_finite(D)
is_extended(::BinaryFormat{K,P,S,D}) where {K,P,S,D} =
    is_extended(D)

"""
    Binary(k::Integer, p::Integer, signedness, domain)
    Binary(T::Type{<:BinaryFormat})
    Binary{K,P,S,D}()

Construct a zero-field binary format instance. Signedness and domain may be
tag instances (`SIGNED`, `UNSIGNED`, `FINITE`, `EXTENDED`) or their concrete
tag types. The integer constructor converts `k` and `p` to `Int16`.

Require `K > 2`, `P > 0`, and `P < K` for signed formats or `P <= K` for
unsigned formats. Invalid bounds or nonconcrete tags raise `ArgumentError`;
integers outside the `Int16` range raise `InexactError` during conversion.
The explicit parameterized constructor requires `K` and `P` already be `Int16`.

A format describes a layout; it does not encode or decode numbers.

```jldoctest
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> BitwidthOf(f), PrecisionOf(f), is_signed(f), is_finite(f)
(5, 2, true, true)
```
"""
struct Binary{K, P, Σ, Δ} <: BinaryFormat{K, P, Σ, Δ}
    function Binary{K, P, Σ, Δ}() where {
        K, P, Σ<:Signedness, Δ<:Domain
    }
        K isa IntFormat && P isa IntFormat ||
            throw(ArgumentError("K and P must be values of type $IntFormat"))
        K > 2 ||
            throw(ArgumentError("K ($K) must be greater than 2"))
        P > 0 ||
            throw(ArgumentError("P ($P) must be greater than 0"))

        isconcretetype(Σ) ||
            throw(ArgumentError("Σ must be a concrete signedness tag type"))
        isconcretetype(Δ) ||
            throw(ArgumentError("Δ must be a concrete domain tag type"))

        if is_unsigned(Σ)
            P <= K ||
                throw(ArgumentError("P ($P) must not exceed K ($K) for unsigned formats"))
        else
            P < K ||
                throw(ArgumentError("P ($P) must be less than K ($K) for signed formats"))
        end

        new{K, P, Σ, Δ}()
    end
end

Binary(k::I, p::I, σ::Signedness, δ::Domain) where {I<:Integer} =
    Binary(k, p, typeof(σ), typeof(δ))

function Binary(k::I, p::I, ::Type{S}, ::Type{D}) where {
    I<:Integer, S<:Signedness, D<:Domain
}
    K = k
    P = IntFormat(p)
    Binary{K, P, S, D}()
end

function Binary(T::Type{<:BinaryFormat})
    Binary(BitwidthOf(T), PrecisionOf(T), SignednessOf(T), DomainOf(T))
end

@inline Base.hash(x::Binary, h::UInt) = hash(typeof(x), h)

"""
    Float3109s.FormatOf(x)

Return the format type associated with `x`. For a `Binary` instance or a datum
type/instance, return the parameterized abstract `BinaryFormat` supertype.
For a format type, return that type unchanged (including a concrete `Binary`
type). This function is public but not exported.
"""
FormatOf(x::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} = x
FormatOf(x::Binary) = supertype(typeof(x))
