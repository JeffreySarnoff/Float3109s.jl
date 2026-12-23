export FINITE, EXTENDED,
    is_finite, is_extended,
    FiniteFormat, ExtendedFormat, Domain

"""Domain tag type for finite formats. Public, not exported; use `FINITE` for its instance."""
struct FiniteFormat end
"""Domain tag type for extended formats. Public, not exported; use `EXTENDED` for its instance."""
struct ExtendedFormat end

"""
    is_finite(x)

Return whether `x` has the finite domain tag. Accept a domain tag type or
instance, a binary format type or instance, or a datum type or instance.
This queries the format's domain, not whether a stored datum has a finite value.
"""
is_finite(::Type{FiniteFormat}) = true
is_finite(::Type{ExtendedFormat}) = false
"""
    is_extended(x)

Return whether `x` has the extended domain tag. Accept a domain tag type or
instance, a binary format type or instance, or a datum type or instance.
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

"""Union of the two domain tag types. Public, not exported; access as `Float3109s.Domain`."""
const Domain = Union{FiniteFormat, ExtendedFormat}
const DomainType = Union{Type{FiniteFormat}, Type{ExtendedFormat}}
const Domains = Union{DomainType, Domain}

"""
    DomainOf(x)

Return the domain tag type for a format or datum **type**, and the tag instance
for a format or datum **instance**. A domain tag instance is returned unchanged.
Use [`is_finite`](@ref) or [`is_extended`](@ref) for a Bool.
"""
DomainOf(x::Domain) = x

format_char(::Type{FiniteFormat}) = FiniteFormatChar
format_char(::Type{ExtendedFormat}) = ExtendedFormatChar
format_char(::FiniteFormat) = FiniteInstanceChar
format_char(::ExtendedFormat) = ExtendedInstanceChar

Base.print(io::IO, x::Domains) =
    print(io, format_char(x))

Base.show(io::IO, x::Domains) =
    print(io, x)

Base.show(io::IO, ::MIME"text/plain", x::Domains) =
    print(io, x)

Base.string(::Type{FiniteFormat}) = FiniteStr
Base.string(::Type{ExtendedFormat}) = ExtendedStr
Base.string(::FiniteFormat) = FiniteFormatStr
Base.string(::ExtendedFormat) = ExtendedFormatStr
