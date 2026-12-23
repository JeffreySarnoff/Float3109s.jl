"""Signedness tag type for unsigned formats. Use `UNSIGNED` for its instance."""
struct UnsignedFormat end
"""Signedness tag type for signed formats. Use `SIGNED` for its instance."""
struct SignedFormat end

"""
    is_unsigned(x)

Return whether `x` describes an unsigned format. Accept a signedness tag type
or instance, a binary format type or instance, or a Datum or Valum type or instance.
"""
is_unsigned(::Type{UnsignedFormat}) = true
is_unsigned(::Type{SignedFormat}) = false
"""
    is_signed(x)

Return whether `x` describes a signed format. Accept a signedness tag type
or instance, a binary format type or instance, or a Datum or Valum type or instance.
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

"""Union of the two signedness tag types. Use `is_signed` and `is_unsigned` to query signedness."""
const Signedness = Union{UnsignedFormat, SignedFormat}
const SignednessType = Union{Type{UnsignedFormat}, Type{SignedFormat}}
const Signednesses = Union{SignednessType, Signedness}

"""Return the signedness tag instance for a format, value, type or tag."""
signedness(x::Signedness) = x
signedness(::Type{T}) where {T<:Signedness} = T()

format_char(::Type{UnsignedFormat}) = UnsignedFormatChar
format_char(::Type{SignedFormat}) = SignedFormatChar
format_char(::UnsignedFormat) = UnsignedInstanceChar
format_char(::SignedFormat) = SignedInstanceChar

Base.print(io::IO, x::Signednesses) =
    print(io, format_char(x))

Base.show(io::IO, x::Signedness) = print(io, x)
Base.show(io::IO, x::SignednessType) = print(io, x)

Base.show(io::IO, ::MIME"text/plain", x::Signednesses) =
    print(io, x)

Base.string(::Type{UnsignedFormat}) = UnsignedStr
Base.string(::Type{SignedFormat}) = SignedStr
Base.string(::UnsignedFormat) = UnsignedFormatStr
Base.string(::SignedFormat) = SignedFormatStr
