"""The two representations of a member of the concrete format F."""
const BinaryValue{F} = Union{Datum{F},Valum{F}}
@inline formatof(::BinaryValue{F}) where F = F()
@inline formatof(::Type{<:BinaryValue{F}}) where F = F()
for query in (:bitwidth,:precisionof,:signedness,:domain,:is_signed,:is_unsigned,:is_finite,:is_extended)
    @eval $query(x::Union{BinaryValue,Type{<:BinaryValue}}) = $query(formatof(x))
end

"""Test whether two formats or values have the same concrete format."""
sameformat(a,b) = formatof(a) === formatof(b)

"""Test for the same format and canonical datum, including canonical NaN."""
samedatum(a::BinaryValue,b::BinaryValue) = sameformat(a,b) && _asdatum(a) === _asdatum(b)
_asdatum(x::Datum) = x
_asdatum(x::Valum) = encode(x)
