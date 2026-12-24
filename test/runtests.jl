using Float3109s
using Test

@testset "Float3109s.jl" begin
    @testset "Binary parameter bounds" begin
        F = Float3109s
        for D in (F.FiniteFormat, F.ExtendedFormat)
            for S in (F.UnsignedFormat, F.SignedFormat)
                x = F.Binary(3, 1, S, D)
                @test F.Binary(3, 1, S(), D()) === x
                @test F.bitwidth(x) === F.IntFormat(3)
                @test F.precisionof(x) === F.IntFormat(1)
                @test F.signedness(x) === S()
                @test F.domain(x) === D()
                @test F.Binary(3, 2, S, D) isa F.Binary
                for (k, p) in ((2, 1), (0, 1), (-1, 1), (3, 0), (3, -1), (3, 4))
                    @test_throws ArgumentError F.Binary(k, p, S, D)
                    @test_throws ArgumentError F.Binary{F.IntFormat(k), F.IntFormat(p), S, D}()
                end
                @test_throws ArgumentError F.Binary{3.0, F.IntFormat(1), S, D}()
                @test_throws ArgumentError F.Binary{F.IntFormat(3), 1.0, S, D}()
            end
            @test F.Binary(3, 3, F.UnsignedFormat, D) isa F.Binary
            @test_throws ArgumentError F.Binary(3, 3, F.SignedFormat, D)
        end
    end
end

@testset "Binary inference and trait validation" begin
    F = Float3109s
    for S in (F.UnsignedFormat, F.SignedFormat), D in (F.FiniteFormat, F.ExtendedFormat)
        T = F.Binary{Int16(5), Int16(2), S, D}
        x = @inferred T()
        @test (@inferred F.signedness(T)) === S()
        @test (@inferred F.domain(T)) === D()
        @test (@inferred F.signedness(x)) === S()
        @test (@inferred F.domain(x)) === D()
        for arg in (T, x)
            @test (@inferred F.bitwidth(arg)) === Int16(5)
            @test (@inferred F.precisionof(arg)) === Int16(2)
            @test (@inferred F.is_unsigned(arg)) === (S === F.UnsignedFormat)
            @test (@inferred F.is_signed(arg)) === (S === F.SignedFormat)
            @test (@inferred F.is_finite(arg)) === (D === F.FiniteFormat)
            @test (@inferred F.is_extended(arg)) === (D === F.ExtendedFormat)
        end
        @test F.Binary(Int32(5), Int8(2), S(), D()) === x
        @test_throws InexactError F.Binary(32768, 2, S, D)
    end
    @test_throws ArgumentError F.Binary(5, 2, F.Signedness, F.FiniteFormat)
    @test_throws ArgumentError F.Binary(5, 2, F.SignedFormat, F.Domain)
end

@testset "Signedness accessor display" begin
    F = Float3109s
    for (S, type_str, instance_str) in (
        (F.UnsignedFormat, F.UnsignedStr, F.UnsignedFormatStr),
        (F.SignedFormat, F.SignedStr, F.SignedFormatStr),
    ), D in (F.FiniteFormat, F.ExtendedFormat)
        T = F.Binary{Int16(5), Int16(2), S, D}
        @test F.signedness(T) === S()
        @test F.signedness(T()) === S()
        for (tag, expected) in ((S, type_str), (F.signedness(T()), instance_str))
            @test string(tag) === expected
            @test sprint(print, tag) == expected
            @test repr(MIME"text/plain"(), tag) == expected
        end
    end
end

@testset "Domain accessor display" begin
    F = Float3109s
    for (D, type_str, instance_str) in (
        (F.FiniteFormat, F.FiniteStr, F.FiniteFormatStr),
        (F.ExtendedFormat, F.ExtendedStr, F.ExtendedFormatStr),
    ), S in (F.UnsignedFormat, F.SignedFormat)
        T = F.Binary{Int16(5), Int16(2), S, D}
        @test F.domain(T) === D()
        @test F.domain(T()) === D()
        for (tag, expected) in ((D, type_str), (F.domain(T()), instance_str))
            @test string(tag) === expected
            @test sprint(print, tag) == expected
            @test repr(tag) == expected
            @test repr(MIME"text/plain"(), tag) == expected
        end
    end
end

@test isempty(Test.detect_ambiguities(Float3109s))
include("values.jl")
include("codecs.jl")
include("projection.jl")
include("projection_pair.jl")
include("encoding.jl")
include("views.jl")
include("transcode.jl")
include("../examples/projection.jl")

@testset "CPU target dispatch" begin
    @static if isdefined(Base, Symbol("@cpu_supports"))
        @test Float3109s._has_avx2() === (Base.@cpu_supports x86_64 avx2)
    else
        @test !Float3109s._has_avx2()
    end
end
