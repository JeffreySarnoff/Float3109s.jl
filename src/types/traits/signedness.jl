export UNSIGNED, SIGNED,
    is_unsigned, is_signed, SignednessOf,
    UnsignedFormat, SignedFormat, Signedness

"""Signedness tag type for unsigned formats. Public, not exported; use `UNSIGNED` for its instance."""
struct UnsignedFormat end
"""Signedness tag type for signed formats. Public, not exported; use `SIGNED` for its instance."""
struct SignedFormat end

"""
    is_unsigned(x)

Return whether `x` describes an unsigned format. Accept a signedness tag type
or instance, a binary format type or instance, or a datum type or instance.
"""
is_unsigned(::Type{UnsignedFormat}) = true
is_unsigned(::Type{SignedFormat}) = false
"""
    is_signed(x)

Return whether `x` describes a signed format. Accept a signedness tag type
or instance, a binary format type or instance, or a datum type or instance.
"""
is_signed(::Type{UnsignedFormat}) = false
is_signed(::Type{SignedFormat}) = true

"""Singleton signedness tag for formats that describe nonnegative values."""
const UNSIGNED = UnsignedFormat()
"""Singleton signedness tag for formats that describe positive and negative values."""
const SIGNED = SignedFormat()

is_unsigned(::UnsignedFormat) = true
is_unsigned(::SignedFormat) = false
is_signed(::UnsignedFormat) = false
is_signed(::SignedFormat) = true

"""Union of the two signedness tag types. Public, not exported; access as `Float3109s.Signedness`."""
const Signedness = Union{UnsignedFormat, SignedFormat}
const SignednessType = Union{Type{UnsignedFormat}, Type{SignedFormat}}
const Signednesses = Union{SignednessType, Signedness}

"""
    SignednessOf(x)

Return the signedness tag type for a format or datum **type**, and the tag
instance for a format or datum **instance**. A signedness tag instance is
returned unchanged. Use [`is_signed`](@ref) or [`is_unsigned`](@ref) for a Bool.
"""
SignednessOf(x::Signedness) = x

format_char(::Type{UnsignedFormat}) = UnsignedFormatChar
format_char(::Type{SignedFormat}) = SignedFormatChar
format_char(::UnsignedFormat) = UnsignedInstanceChar
format_char(::SignedFormat) = SignedInstanceChar

Base.print(io::IO, x::Signednesses) =
    print(io, format_char(x))

Base.show(io::IO, x::Signednesses) =
    print(io, x)

Base.show(io::IO, ::MIME"text/plain", x::Signednesses) =
    print(io, x)

Base.string(::Type{UnsignedFormat}) = UnsignedStr
Base.string(::Type{SignedFormat}) = SignedStr
Base.string(::UnsignedFormat) = UnsignedFormatStr
Base.string(::SignedFormat) = SignedFormatStr
