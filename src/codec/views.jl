abstract type _CodecView{T} <: AbstractVector{T} end
Base.IndexStyle(::Type{<:_CodecView}) = IndexLinear()
Base.copy(v::_CodecView) = collect(v)

# A composition can be elided only for a canonical typed source.
struct _IdentityView{T} <: _CodecView{T}
    source::Vector{T}
end
Base.size(v::_IdentityView) = size(v.source)
Base.@propagate_inbounds Base.getindex(v::_IdentityView,i::Int) = v.source[i]
Base.collect(v::_IdentityView) = copy(v.source)
