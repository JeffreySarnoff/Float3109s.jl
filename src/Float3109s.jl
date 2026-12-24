module Float3109s
import Base: transcode
using SIMD: Vec

export BinaryFormat, Binary, SIGNED, UNSIGNED, FINITE, EXTENDED,
       Datum, Valum, BinaryValue, formatof, bitwidth, precisionof,
       signedness, domain, is_signed, is_unsigned, is_finite, is_extended,
       codeof, valueof, sameformat, samedatum,
       encode, decode, encode!, decode!, encodedview, decodedview,
       transcode, transcode!, project, Projection, roundof, satof, RoundToOdd,
       StochasticA, StochasticB, StochasticC,
       SaturationMode, SatFinite, SatPropagate, SatNone
public SignedFormat, UnsignedFormat, FiniteFormat, ExtendedFormat

include("constants.jl")
include("types/traits/signedness.jl")
include("types/traits/domain.jl")
include("types/Binary.jl")
include("types/Datum.jl")
include("types/Valum.jl")
include("types/values.jl")

include("codec/common.jl")
include("codec/tables.jl")
include("decode/scalar.jl")
include("encode/scalar.jl")
include("encode/validation.jl")
include("projection/stochastic.jl")
include("projection/modes.jl")
include("projection/project.jl")

include("decode/batch.jl")
include("encode/shuffle.jl")
include("encode/batch.jl")
include("codec/views.jl")
include("decode/view.jl")
include("encode/view.jl")
include("encode/transcode.jl")

end
