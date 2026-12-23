@testset "Numerical and structural equality" begin
    f = Binary(4,2,SIGNED,FINITE)
    g = Binary(8,4,SIGNED,EXTENDED)
    F = typeof(f)
    v = @inferred Valum{F}(1.0)
    d = @inferred Datum{F}(4)
    @test (@inferred encode(v)) === d
    @test (@inferred decode(d)) === v
    @test (@inferred transcode(g,v)) === g(1f0)
    @test (@inferred transcode(g,d)) === encode(g,1.0)
    @test (@inferred project(f,1.0,RoundNearest,SatNone)) === v
    for x in (v,d,f,F,typeof(v),typeof(d),supertype(F))
        @test formatof(x) === f && sameformat(x,d)
        @test bitwidth(x) == 4 && precisionof(x) == 2
        @test signedness(x) === SIGNED && domain(x) === FINITE
        @test is_signed(x) && !is_unsigned(x) && is_finite(x) && !is_extended(x)
    end
    @test samedatum(v,d) && !samedatum(v,g(1f0))
    @test d != Datum(g,4) && d != v
    @test length(Set(Any[d,Datum(g,4),Datum(f,4)])) == 2
    for x in (1,1f0,1.0,g(1f0))
        @test v == x && x == v && isequal(v,x) && isequal(x,v)
        @test !isless(v,x) && !isless(x,v) && hash(v) == hash(x)
        @test Dict{Any,Int}(v=>5)[x] == 5
    end
    @test Float32(v) === 1f0 && Float64(v) === 1.0
    @test isfinite(v) && isinf(g(-Inf)) && signbit(g(-Inf))
    @test f(-0.0) === f(0f0) && !isequal(-0.0,f(0f0)) && isless(-0.0,f(0f0))
    n = f(reinterpret(Float32,0xff800001))
    @test n === f(NaN) && n != n && samedatum(n,encode(n))
    @test isequal(n,g(NaN)) && hash(n) == hash(NaN32)
    @test occursin("0x04",repr(d)) && occursin("1.0f0",repr(v))
    for c in (-1,16,0x0100,typemax(UInt128),big(2)^100)
        @test_throws DomainError Datum{F}(c)
        @test_throws DomainError decode(f,c)
    end
    for x in (nextfloat(1.0),prevfloat(1.0),nextfloat(0.0),floatmax(Float64),1.125f0,Inf)
        @test_throws DomainError Valum{F}(x)
        @test_throws DomainError encode(f,x)
    end
    @test_throws MethodError f(1)
    @test_throws MethodError f(NaN,RoundFromZero,SatNone)
    @test_throws MethodError encode(f,1f0;checked=false)
    @test_throws ErrorException v + v
    for h in (Binary(9,1,SIGNED,FINITE),Binary(4,4,UNSIGNED,EXTENDED))
        @test_throws ArgumentError Datum(h,0)
        @test_throws ArgumentError h(0f0)
        @test_throws ArgumentError transcode(h,d)
        @test_throws ArgumentError h(0.0,RoundUp,SatNone)
    end
end

@testset "Concrete carriers" begin
    f = Binary(4,2,SIGNED,FINITE)
    mixed = Union{UInt8,UInt16}[0x01]
    @test_throws ArgumentError decodedview(f,mixed)
    @test_throws ArgumentError decode!(zeros(Float32,1),f,mixed)
    @test_throws ArgumentError encode!(mixed,f,zeros(Float32,1))
    @test_throws ArgumentError transcode!(mixed,f,decodedview(f,UInt8[0]))
end
