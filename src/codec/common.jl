# Discard the macro call before lowering on Julia builds that lack it.
# On supported builds, keep the feature query local to the codegen target.
@static if isdefined(Base, Symbol("@cpu_supports"))
    @inline _has_avx2() = Base.@cpu_supports x86_64 avx2
else
    @inline _has_avx2() = false
end

@inline _bits(x::Float32) = reinterpret(UInt32, x)
@inline _float(w::UInt32) = reinterpret(Float32, w)
@inline _pow2(e) = _float(UInt32(127 + e) << 23)

@inline _code(c::UIntDatum) = c
@inline _code(x::Datum) = x.code

@inline _check_layout(x) = isconcretetype(eltype(x)) || throw(ArgumentError("codec vectors need a concrete element type"))

@inline function _check_buffers(dst, src)
    length(dst) == length(src) || throw(DimensionMismatch("codec buffer lengths differ"))
    Base.mightalias(dst, src) && throw(ArgumentError("codec buffers must be disjoint"))
    _check_layout(src)
    _check_layout(dst)
end

const _V8 = NTuple{8,VecElement{Float32}}
const _B8 = NTuple{8,VecElement{UInt8}}
@inline function _check_codes(::Binary{K},src) where K
    if K < 8 || sizeof(eltype(src)) > 1
        # Any out-of-range code sets a bit at position K or higher.
        combined = sizeof(eltype(src)) == 1 ? UInt8(0) : UInt16(0)
        @inbounds @simd for i in eachindex(src)
            combined |= _code(src[i])
        end
        combined >= 1<<K && throw(DomainError(K, "input contains an out-of-range code"))
    end
    nothing
end

@inline _check_codes(::Binary,::Vector{<:Datum}) = nothing
@inline _value(x::Float32) = x
@inline _value(x::Valum) = valueof(x)
@inline _storevalue(::Type{Float32},x) = x
@inline _storevalue(::Type{Valum{F}},x) where F = Valum{F}(_trusted,x)
@inline _storecode(::Type{T},c) where {T<:UIntDatum} = T(c)
@inline _storecode(::Type{Datum{F}},c) where F = Datum{F}(_trusted,c)
