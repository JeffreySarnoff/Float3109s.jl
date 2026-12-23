# §4.7.2. Build once, in Float64 so that the smallest Binary8p1u value
# is rounded to Float32 only after the exact exponent has been applied.
function _reference(k, p, signed, extended, c)
    n = 1 << (k - signed)
    m = c % n
    c == (signed ? n : n-1) && return NaN32
    extended && m == n - (signed ? 1 : 2) && return c < n ? Inf32 : -Inf32
    q = 1 << (p-1)
    b = 1 << (k-p-signed)
    e, t = divrem(m, q)
    v = ldexp(Float64(e == 0 ? t : q+t), max(e, 1)-b+1-p)
    Float32(c < n ? v : -v)
end

const _forward = [Float32[_reference(k,p,s,x,c) for c in 0:(1<<k)-1]
                  for k in 3:8 for p in 1:k-1 for s in (false,true) for x in (false,true)]

@inline _table(f) = @inbounds _forward[_tableindex(f)]

@inline _lookup(table, c) = @inbounds table[Int(c)+1]

# Indexed by (source,target). The temporary sets are dropped after precompilation.
@enum _Relation::UInt8 _identical _embedding _partial
const _relations = let
    words = [reinterpret(UInt32,t) for t in _forward]
    sets = Set.(words)
    [length(a) <= length(b) && a == view(b,1:length(a)) ? _identical :
     issubset(sets[i],sets[j]) ? _embedding : _partial
     for (i,a) in enumerate(words), (j,b) in enumerate(words)]
end
@inline _relation(f,g) = f === g ? _identical : _relations[_tableindex(f),_tableindex(g)]
