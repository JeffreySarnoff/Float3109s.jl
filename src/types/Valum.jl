"""
    Valum(format, x::Union{Float32,Float64})
    Valum{F}(x)
    f(x)

An exact numerical member of format F, stored as canonical Float32.
Both zero signs become positive zero and NaNs share one representation.
Use [`project`](@ref) to supply rounding and saturation explicitly.
"""
struct Valum{F<:Binary} <: AbstractFloat
    value::Float32
    Valum{F}(::_Trusted,x::Float32) where {F<:Binary} = new{F}(x)
end

"""Extract the exact Float32 payload of a Valum."""
@inline valueof(v::Valum) = v.value
Base.Float32(v::Valum) = valueof(v)
Base.Float64(v::Valum) = Float64(valueof(v))
Base.show(io::IO,v::Valum) = print(io,"Valum(",formatof(v),", ",repr(valueof(v)),")")
Base.hash(v::Valum,h::UInt) = hash(valueof(v),h)
for op in (:iszero,:isnan,:isinf,:isfinite,:signbit)
    @eval Base.$op(v::Valum) = Base.$op(valueof(v))
end
for op in (:(==),:isequal,:isless,:<,:<=)
    @eval begin
        Base.$op(x::Valum,y::Valum) = Base.$op(valueof(x),valueof(y))
        Base.$op(x::Valum,y::Union{Float16,Float32,Float64,Integer}) = Base.$op(valueof(x),y)
        Base.$op(x::Union{Float16,Float32,Float64,Integer},y::Valum) = Base.$op(x,valueof(y))
    end
end

# Julia's dimension-wise mapped reductions query zero(eltype(source)).
Base.zero(::Type{Valum{F}}) where F = Valum{F}(0f0)
