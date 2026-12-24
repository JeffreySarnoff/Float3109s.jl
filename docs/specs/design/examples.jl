# -- membership
using Float3109s
f = Binary(4, 2, SIGNED, FINITE)
d = Datum(f, 0x04)
v = f(1.0f0)
@assert decode(d) === v && encode(v) === d
@assert codeof(d) === 0x04 && valueof(v) === 1.0f0
@assert samedatum(f(NaN), Datum(f, 0x08))

# -- rounding
@assert f(1.125f0, RoundUp, SatFinite) === f(1.5)
@assert f(1.25, RoundNearest, SatFinite) === f(1.0)
@assert f(nextfloat(1.25), RoundNearest, SatFinite) === f(1.5)
e = Binary(4, 2, SIGNED, EXTENDED)
@assert e(4.0, RoundNearest, SatPropagate) === e(2.0)
@assert e(Inf, RoundNearest, SatPropagate) === e(Inf)

# -- selection
codes = UInt8[4, 4, 5]
table = decodedview(f)
live = decodedview(f, codes)
saved = collect(live)
codes[1] = 5
@assert live[1] === table[6] === f(1.5)
@assert saved[1] === table[5] === f(1.0)

# -- conversion
g = Binary(8, 4, SIGNED, EXTENDED)
@assert codeof(transcode(g, d)) === 0x40
@assert transcode(g, v) === g(1.0)
@assert !sameformat(v, g(1.0)) && v == g(1.0)

# -- failure
out = fill(f(1.0), 3)
try
    decode!(out, UInt16[0, 4, 256])
    error("invalid source accepted")
catch err
    err isa DomainError || rethrow()
end
@assert all(==(f(1.0)), out)

# -- invariants
# These checks depend on the implementation at the documented revision.
let M = Float3109s
    @assert sizeof(d) == 1 && sizeof(v) == 4
    @assert isbitstype(typeof(d)) && isbitstype(typeof(v))

    # The two lower-level examples on pages 4 and 5.
    try
        f(1.125)
        error("nonmember accepted")
    catch err
        err isa DomainError || rethrow()
    end
    x = 1.25 + 2.0^-30
    @assert f(x, RoundNearest, SatFinite) === f(1.5)
    @assert f(Float32(x), RoundNearest, SatFinite) === f(1.0)
    tiny = decode(Binary(8, 1, UNSIGNED, FINITE), 1)
    @assert reinterpret(UInt32, valueof(tiny)) == 0x00400000

    relations = map(r -> count(==(r), M._relations), instances(M._Relation))
    @assert relations == (110, 1269, 10285)
    @assert sum(relations[2:end]) * 256 * sizeof(UInt16) == 5_915_648
    tables = (M._forward, M._reverse, M._validation, M._packed_forward,
              M._hashed, M._shuffle_tables)
    @assert map(t -> count(!isempty, t), tables) == (108, 27, 108, 24, 6, 18)
    sizes = map(t -> sum(sizeof, t), tables)
    @assert sizes == (49_152, 125_952, 1_513_472, 1_152, 192, 336)
    @assert sum(sizes) + sizeof(M._relations) == 1_701_920

    n = 0
    for k in 3:8, p in 1:k-1, s in (SIGNED, UNSIGNED), tag in (FINITE, EXTENDED)
        h = Binary(k, p, s, tag)
        for (i, member) in enumerate(decodedview(h))
            @assert encode(member) === Datum(h, i - 1)
            @assert decode(encode(member)) === member
            @assert iszero(reinterpret(UInt32, valueof(member)) & 0xffff)
            n += 1
        end
    end
    @assert n == 12_288
end
