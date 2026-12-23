struct _EncodedView{F,T} <: _CodecView{Datum{F}}
    format::F
    values::Vector{T}
    function _EncodedView(f::Binary,x::Vector{T}) where T
        _checkformat(f)
        new{typeof(f),T}(f,x)
    end
end

"""
    encodedview(format, values::Vector{Float32})
    encodedview(valums)

Read Datums from a live vector. Each raw Float32 must be exact when read.
Use `sum(codeof, view)` for a UInt64 reduction without an intermediate vector.
"""
encodedview(f::_Format,x::Vector{Float32}) = _EncodedView(formatof(f),x)
encodedview(src::Vector{Valum{F}}) where F = _EncodedView(F(),src)
Base.size(v::_EncodedView) = size(v.values)
Base.@propagate_inbounds function Base.getindex(v::_EncodedView{F,T},i::Int) where {F,T}
    x = v.values[i]
    T === Float32 ? encode(v.format,x) : encode(x)
end
Base.collect(v::_EncodedView{F}) where F = encode!(Vector{Datum{F}}(undef,length(v)),v.values)

# Raw data still needs validation on every access, even after inversion.
struct _InverseView{T,V} <: _CodecView{T}
    source::V
end
Base.size(v::_InverseView) = size(v.source)
Base.@propagate_inbounds Base.getindex(v::_InverseView{T},i::Int) where T =
    T <: Datum ? encode(v.source[i]) : decode(v.source[i])
encodedview(v::_DecodedView{F,C}) where {F,C} =
    C <: Vector{Datum{F}} ? _IdentityView(v.codes) : _InverseView{Datum{F},typeof(v)}(v)
decodedview(v::_EncodedView{F,T}) where {F,T} =
    T === Valum{F} ? _IdentityView(v.values) : _InverseView{Valum{F},typeof(v)}(v)
encodedview(v::_IdentityView{<:Valum}) = encodedview(v.source)
decodedview(v::_IdentityView{<:Datum}) = decodedview(v.source)

function decode!(dst::Vector{Valum{F}},v::_EncodedView{F,T}) where {F,T}
    src = v.values
    _check_buffers(dst,src)
    T === Valum{F} && return copyto!(dst,src)
    _valid_batch(v.format,src) || _invalid_batch(v.format,src)
    @inbounds @simd for i in eachindex(src)
        dst[i] = Valum{F}(_trusted,_canonical(src[i]))
    end
    dst
end

function _sum_codes(v::_EncodedView{F,C},::Type{A}) where {F,C,A}
    f = v.format
    t = _validation[_tableindex(f)]
    good = true
    total = zero(A)
    @inbounds @simd for x in v.values
        if C === Float32
            c,valid = _packed_code(f,x,t)
            good &= valid
        else
            c = _bulk_code(f,_value(x))
        end
        total += A(c)
    end
    good || _invalid_batch(f,v.values)
    UInt64(total)
end

function Base.sum(::typeof(codeof),v::_EncodedView{F,C};kwargs...) where {F,C}
    isempty(kwargs) || return sum(x -> UInt64(codeof(x)),v;init=UInt64(0),kwargs...)
    f = v.format
    if C !== Float32 && _register_write(f) && length(v) >= 16 && (Base.@cpu_supports x86_64 avx2)
        return _shuffle_codes(nothing,f,v.values,Val(true))
    end
    # Even if every code is 255, no intermediate lane can overflow.
    length(v) <= typemax(UInt32) ÷ 255 ? _sum_codes(v,UInt32) : _sum_codes(v,UInt64)
end

# Base would otherwise widen UInt8 only to the platform word size.
Base.sum(::typeof(codeof),xs::Union{Vector{<:Datum},_IdentityView{<:Datum},_InverseView{<:Datum}};kwargs...) =
    sum(x -> UInt64(codeof(x)),xs;init=UInt64(0),kwargs...)

Base.sum(::typeof(valueof),xs::Union{_IdentityView{<:Valum},_InverseView{<:Valum}};kwargs...) =
    sum(x -> valueof(x),xs;init=0f0,kwargs...)
