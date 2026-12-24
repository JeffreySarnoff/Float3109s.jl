# The variant specializes the decision. Bit counts and samples stay data.
struct _Stochastic{V, T}
    n::UInt8
    bits::T
end

@inline function _bitcount(n::Integer)
    0 <= n <= 16 || throw(DomainError(n, "stochastic width must be in 0:16"))
    UInt8(n)
end

@inline function _sample(::Val{V}, n::UInt8, bits::Integer) where V
    0 <= bits < (1 << n) || throw(DomainError(bits, "sample must satisfy 0 ≤ R < 2^N"))
    _Stochastic{V, UInt16}(n, UInt16(bits))
end

@inline _stochastic(v, n::Integer, bits::Integer) = _sample(v, _bitcount(n), bits)

function _stochastic(::Val{V}, n::Integer, bits::AbstractVector{<:Integer}) where V
    _Stochastic{V, typeof(bits)}(_bitcount(n), bits)
end

"""
    StochasticA(n, bits)

Use the floor of the scaled fractional remainder with n caller-supplied bits.
Use `0 ≤ n ≤ 16` and an integer `0 ≤ bits < 2^n` or a vector of such samples
for indexed projection. Samples are validated before conversion to UInt16.
"""
StochasticA(n, bits) = _stochastic(Val(:A), n, bits)
"""Stochastic variant B uses the midpoint of each random interval. See [`StochasticA`](@ref)."""
StochasticB(n, bits) = _stochastic(Val(:B), n, bits)
"""Stochastic variant C rounds the scaled remainder to nearest, ties to even. See [`StochasticA`](@ref)."""
StochasticC(n, bits) = _stochastic(Val(:C), n, bits)

# §4.7.4. With M = 2^N and t = M - R, compare z = r*M against
# the first accepted value. The half-step tie in C favors even t.
@inline _away(::Val{:A}, z, t) = z >= t
@inline _away(::Val{:B}, z, t) = z >= t - 0.5
@inline _away(::Val{:C}, z, t) = round(z) >= t

@inline function _increment(mode::_Stochastic{V, UInt16}, r, m, neg) where V
    # Widen first. At N=16 the scale itself needs 17 bits.
    scale = 1 << mode.n
    # Every threshold through 65536 is exactly representable as Float64.
    _away(Val(V), r * scale, Float64(scale - Int(mode.bits)))
end
