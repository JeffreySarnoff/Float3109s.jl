"""Domain tag type for finite formats. Use `FINITE` for its instance."""
struct FiniteFormat end
"""Domain tag type for extended formats. Use `EXTENDED` for its instance."""
struct ExtendedFormat end

"""
    is_finite(x)

Return whether `x` has the finite domain tag. Accept a domain tag type or
instance, a binary format type or instance, or a Datum or Valum type or instance.
Use `isfinite(v)` to test the numerical value of a Valum.
"""
is_finite(::Type{FiniteFormat}) = true
is_finite(::Type{ExtendedFormat}) = false
"""
    is_extended(x)

Return whether `x` has the extended domain tag. Accept a domain tag type or
instance, a binary format type or instance, or a Datum or Valum type or instance.
"""
is_extended(::Type{FiniteFormat}) = false
is_extended(::Type{ExtendedFormat}) = true

"""Singleton domain tag for a format intended to exclude infinities."""
const FINITE = FiniteFormat()
"""Singleton domain tag for a format intended to include infinities."""
const EXTENDED = ExtendedFormat()

is_finite(::FiniteFormat) = true
is_finite(::ExtendedFormat) = false
is_extended(::FiniteFormat) = false
is_extended(::ExtendedFormat) = true

"""Union of the two domain tag types. Use `is_finite` and `is_extended` to query the domain."""
const Domain = Union{FiniteFormat, ExtendedFormat}
const DomainType = Union{Type{FiniteFormat}, Type{ExtendedFormat}}
const Domains = Union{DomainType, Domain}

"""Return the domain tag instance for a format, value, type or tag."""
domain(x::Domain) = x
domain(::Type{T}) where {T<:Domain} = T()

format_char(::Type{FiniteFormat}) = FiniteFormatChar
format_char(::Type{ExtendedFormat}) = ExtendedFormatChar
format_char(::FiniteFormat) = FiniteInstanceChar
format_char(::ExtendedFormat) = ExtendedInstanceChar

Base.print(io::IO, x::Domains) =
    print(io, format_char(x))

Base.show(io::IO, x::Domain) = print(io, x)
Base.show(io::IO, x::DomainType) = print(io, x)

Base.show(io::IO, ::MIME"text/plain", x::Domains) =
    print(io, x)

Base.string(::Type{FiniteFormat}) = FiniteStr
Base.string(::Type{ExtendedFormat}) = ExtendedStr
Base.string(::FiniteFormat) = FiniteFormatStr
Base.string(::ExtendedFormat) = ExtendedFormatStr
