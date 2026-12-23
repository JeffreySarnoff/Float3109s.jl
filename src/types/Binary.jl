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
    bitwidth(x)

Return the bitwidth parameter of a binary format or typed value, supplied as a type
or an instance. Validated formats store this parameter as `Int16`.
"""
bitwidth(::Type{<:BinaryFormat{K}}) where {K} = K
"""
    precisionof(x)

Return the significand precision parameter of a binary format or typed value,
supplied as a type or an instance. Precision counts the implicit leading bit.
Validated formats store this parameter as `Int16`.
"""
precisionof(::Type{<:BinaryFormat{K,P}}) where {K,P} = P
signedness(::Type{<:BinaryFormat{K,P,S}}) where {K,P,S} = S()
domain(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} = D()

is_unsigned(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_unsigned(S)
is_signed(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_signed(S)
is_finite(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_finite(D)
is_extended(::Type{<:BinaryFormat{K,P,S,D}}) where {K,P,S,D} =
    is_extended(D)

bitwidth(::BinaryFormat{K}) where {K} = K
precisionof(::BinaryFormat{K,P}) where {K,P} = P
signedness(::BinaryFormat{K,P,S}) where {K,P,S} = S()
domain(::BinaryFormat{K,P,S,D}) where {K,P,S,D} = D()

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

The exact codecs support `3 ≤ K ≤ 8` and `1 ≤ P < K` for both signedness tags.
Use [`encode`](@ref) and [`decode`](@ref) with a supported format.

```jldoctest
julia> f = Binary(5, 2, SIGNED, FINITE);

julia> bitwidth(f), precisionof(f), is_signed(f), is_finite(f)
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

Binary(k::Integer, p::Integer, σ::Signedness, δ::Domain) =
    Binary(k, p, typeof(σ), typeof(δ))

function Binary(k::Integer, p::Integer, ::Type{S}, ::Type{D}) where {
    S<:Signedness, D<:Domain
}
    K = IntFormat(k)
    P = IntFormat(p)
    Binary{K, P, S, D}()
end

function Binary(T::Type{<:BinaryFormat})
    Binary(bitwidth(T), precisionof(T), signedness(T), domain(T))
end

@inline Base.hash(x::Binary, h::UInt) = hash(typeof(x), h)

"""Return the concrete format instance associated with a format, typed value or type."""
formatof(f::Binary) = f
formatof(::Type{F}) where {F<:BinaryFormat} = Binary(F)
const _Format = Union{Binary,Type{<:BinaryFormat}}
const _Host = Union{Float32,Float64}

function Base.show(io::IO, f::Binary)
    print(io,"Binary(",bitwidth(f),", ",precisionof(f),", ",
          is_signed(f) ? "SIGNED" : "UNSIGNED",", ",
          is_extended(f) ? "EXTENDED" : "FINITE",")")
end

@inline function _checkformat(f::Binary{K,P}) where {K,P}
    3 <= K <= 8 && 1 <= P < K ||
        throw(ArgumentError("byte codecs require 3 ≤ K ≤ 8 and 1 ≤ P < K"))
end

# One dense index for the 27 supported (K,P) pairs, ordered by width.
@inline _slot(k, p) = (k-2)*(k-1)÷2 - 1 + p
@inline function _tableindex(f::Binary{K,P}) where {K,P}
    i = _slot(Int(K), Int(P))
    4*(i-1) + 2*is_signed(f) + is_extended(f) + 1
end
