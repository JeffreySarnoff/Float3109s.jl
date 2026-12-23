struct _Trusted end
const _trusted = _Trusted()

"""
    Datum(format, code::Integer)
    Datum{F}(code::Integer)

A validated one-byte code in the concrete format F. Check the integer
before narrowing it. Equality compares both the format and the code.
"""
struct Datum{F<:Binary}
    code::UInt8
    Datum{F}(::_Trusted,c::UInt8) where {F<:Binary} = new{F}(c)
end

@inline function Datum(f::Binary{K}, c::Integer) where K
    _checkformat(f)
    0 <= c < 1<<K || throw(DomainError(c,"code does not fit the format"))
    Datum{typeof(f)}(_trusted,UInt8(c))
end
Datum(t::Type{<:BinaryFormat}, c::Integer) = Datum(Binary(t),c)
Datum{F}(c::Integer) where {F<:Binary} = Datum(F(),c)

"""Extract the UInt8 code stored in a Datum."""
@inline codeof(x::Datum) = x.code
Base.:(==)(a::Datum,b::Datum) = a === b
Base.isequal(a::Datum,b::Datum) = a === b
Base.hash(d::Datum{F},h::UInt) where F = hash(d.code,hash(F,h))
Base.show(io::IO,d::Datum) = print(io,"Datum(",formatof(d),", ",repr(codeof(d)),")")
