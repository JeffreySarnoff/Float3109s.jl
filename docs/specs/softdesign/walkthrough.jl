# -- setup
using Float3109s, Test
const f = Binary(4, 2, SIGNED, FINITE)
const F = typeof(f)
d = Datum(f, 0x04)
v = @inferred decode(d)
@test v isa Valum{F}
@test (@inferred encode(v)) === d
@test sizeof(f) == 0
@test (sizeof(d), sizeof(v)) == (1, 4)

# -- exact
@test f(1.0) === v
@test_throws DomainError f(1.125)
@test_throws DomainError Datum(f, 256)
@test samedatum(f(NaN), Datum(f, 8))
@test !signbit(f(-0.0))

# -- project
@test f === Binary(4, 2, SIGNED, FINITE)
x = 1.25 + 2.0^-30
p = Projection(RoundNearest, SatFinite)
@test p(f, x) === f(1.5)
@test f(Float32(x), p) === f(1.0)
e = Binary(4, 2, SIGNED, EXTENDED)
@test e(4.0, RoundUp, SatPropagate) === e(2.0)
@test e(Inf, RoundUp, SatPropagate) === e(Inf)

# -- live
codes = UInt8[4, 4, 5]
live = decodedview(f, codes)
snap = collect(live)
codes[1] = 5
@test live[1] === f(1.5)
@test snap[1] === f(1.0)
codes[1] = 16
@test_throws DomainError live[1]

# -- batch
dst = fill(d, 17)
xs = fill(1.5f0, 17)
xs[end] = 1.125f0
@test_throws DomainError encode!(dst, xs)
@test all(==(d), dst)
xs[end] = 1.5f0
@test encode!(dst, xs) === dst
@test all(z -> codeof(z) == 5, dst)

# -- lanes
c = UInt8[4, 12, 5, 13, 6, 14, 7, 15]
out = Vector{Float32}(undef, 8)
decode!(out, f, c)
@test out == [1, -1, 1.5, -1.5, 2, -2, 3, -3]

# -- pairs
g = Binary(8, 4, SIGNED, EXTENDED)
a = fill(d, 32)
b = fill(Datum(g, 0), 32)
@test transcode!(b, a) === b
@test all(z -> codeof(z) == 0x40, b)
b[1] = encode(g, 1.5)
b[end] = encode(g, 1.125)
@test_throws DomainError transcode!(a, b)
@test all(==(d), a)

# -- sum
ds = repeat(Datum.(Ref(f), c), 4)
@test sum(valueof, decodedview(ds)) == 0f0
vs = collect(decodedview(ds))
@test sum(codeof, encodedview(vs)) == 304

# -- inspect
using InteractiveUtils
unpack!(y, a) = decode!(y, f, a)
@test (@inferred unpack!(out, c)) === out
if "--inspect" in ARGS
    @code_warntype unpack!(out, c)
    @code_llvm debuginfo=:none unpack!(out, c)
end

# -- audit
@testset "Illustrated design" begin
    M = Float3109s
    @test map(r -> count(==(r), M._relations), instances(M._Relation)) ==
          (110, 1269, 10285)
    @test count(!isempty, M._hashed) == 6
    @test count(!isempty, M._shuffle_tables) == 18
    @test reinterpret(UInt32, M._packed_forward[M._tableindex(f)][5]) == 0x3f80bf80
    @test M._scalar_code(f, 1.125f0) == M._scalar_code(f, 1f0) == 4
    @test sizeof(typeof(d)) == 1 && sizeof(typeof(v)) == 4
    @test sum(length, M._forward) == 12288
    @test all(t -> all(x -> iszero(reinterpret(UInt32, x) & 0xffff), t), M._forward)
    for T in (UInt8, UInt16), n in (0, 1, 7, 8, 9, 15, 16, 17, 31, 32, 33)
        src = T[mod(i, 16) for i in 0:n-1]
        y = Vector{Float32}(undef, n)
        @test isequal(unpack!(y, src), map(i -> valueof(decode(f, i)), src))
        n == 0 && continue
        fill!(y, 42f0)
        src[end] = T(16)
        @test_throws DomainError unpack!(y, src)
        @test all(==(42f0), y)
    end
end

# Follow the non-inlined calls for this one specialization.
if "--inspect" in ARGS
    let M = Float3109s
        println("AVX2 selected: ", M._has_avx2())
        @code_llvm debuginfo=:none M._decode_batch!(out, f, c)
        if M._has_avx2()
            table = M._table(f)
            packed = M._packed_forward[M._tableindex(f)]
            @code_native debuginfo=:none M._register_decode!(out, c, table, packed, Val(bitwidth(f)))
        end
    end
end

@testset "Dense format indexing" begin
    M = Float3109s
    formats = [Binary(k, p, s, tag) for k in 3:8 for p in 1:k-1
               for s in (UNSIGNED, SIGNED) for tag in (FINITE, EXTENDED)]
    @test M._tableindex.(formats) == collect(1:108)
    @test M._tableindex(f) == 15
    @test M._forward[15][5] === 1f0
    tables = (M._forward, M._reverse, M._validation, M._packed_forward,
              M._hashed, M._shuffle_tables)
    @test map(t -> sum(sizeof, t), tables) ==
          (49_152, 125_952, 1_513_472, 1_152, 192, 336)
    @test sizeof(M._relations) == 11_664
end
