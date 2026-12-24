# Direct integer forms of §4.7.4, independent of the floating-point kernel.
function stochastic_reference(variant,r,n,sample)
    scale = big(1) << n
    z = Rational{BigInt}(r)*scale
    variant === StochasticA && return floor(BigInt,z) + sample >= scale
    variant === StochasticB && return floor(BigInt,2z) + 2*big(sample) + 1 >= 2scale
    q,t = divrem(numerator(z),denominator(z))
    twice = 2t
    up = twice > denominator(z) || (twice == denominator(z) && isodd(q))
    q + up + sample >= scale
end

@testset "First-class projection" begin
    f = Binary(4,2,SIGNED,FINITE)
    for rm in modes, sat in saturations
        p = Projection(rm,sat)
        @test p isa Projection && isbitstype(typeof(p)) && sizeof(p) == 0
        @test roundof(p) === rm && satof(p) === sat
        @test p[5] === p
        @test (@inferred p(f,1.25)) === f(1.25,rm,sat)
        @test f(1.25f0,p) === project(typeof(f),1.25,p) === project(f,1.25,rm,sat)
        @test f.([1.25,1.0],p) == [p(f,1.25),f(1.0)]
    end
    @test_throws MethodError Projection(RoundFromZero,SatNone)
    @test_throws MethodError Projection(SatFinite,RoundNearest)
    @test_throws DomainError f(1.125)
    for variant in (StochasticA,StochasticB,StochasticC)
        @test_throws DomainError variant(-1,0)
        @test_throws DomainError variant(3,-1)
        @test_throws DomainError variant(3,8)
        @test_throws DomainError variant(17,0)
        @test_throws DomainError variant(17,UInt16[])
        @test_throws DomainError variant(16,65536)
        @test variant(16,65535) === variant(16,0xffff)
        samples = UInt8[0,3]
        seq = Projection(variant(2,samples),SatFinite)
        @test (@inferred seq[1](f,1.125)) === f(1.0)
        @test seq[2](f,1.125) === f(1.5)
        @test_throws BoundsError seq[3]
        @test_throws ArgumentError f(1.125,seq)
        @test_throws ArgumentError f(1.125,roundof(seq),satof(seq))
        @test_throws ArgumentError project(typeof(f),1.125,seq)
        saved = seq[1]
        for sat in saturations
            p = Projection(variant(2,3),sat)
            @test p(f,3.25) === (sat === SatNone ? f(NaN) : f(3.0))
            @test p(f,3.0) === f(3.0)
        end
        samples[1] = 4
        @test_throws DomainError seq[1]
        @test saved(f,1.125) === f(1.0)
    end
end

@testset "Stochastic thresholds and ties" begin
    f = Binary(4,2,SIGNED,FINITE)
    for variant in (StochasticA,StochasticB,StochasticC), n in 0:5, bits in 0:(1<<n)-1
        p = Projection(variant(n,bits),SatFinite)
        for j in 1:(2<<n)-1
            x = 1 + ldexp(Float64(j),-n-2)
            for y in (prevfloat(x),x,nextfloat(x))
                away = stochastic_reference(variant,2(y-1),n,bits)
                @test valueof(p(f,y)) == (away ? 1.5 : 1.0)
                @test valueof(p(f,-y)) == (away ? -1.5 : -1.0)
            end
        end
    end
    for variant in (StochasticA,StochasticB,StochasticC), n in 6:16
        scale = 1 << n
        for bits in (0,1,scale÷2,scale-2,scale-1)
            mode = variant(n,bits)
            t = (scale-bits-(variant === StochasticA ? 0.0 : 0.5))/scale
            for r in (0.0,nextfloat(0.0),prevfloat(t),t,nextfloat(t),prevfloat(1.0))
                r >= 1 && continue
                @test Float3109s._increment(mode,r,0,false) == stochastic_reference(variant,r,n,bits)
            end
        end
    end
end

function check_stochastic_grid(@nospecialize(f))
    values = datum_values(Int(bitwidth(f)),Int(precisionof(f)),is_signed(f),is_extended(f))
    step = values[2]
    for variant in (StochasticA,StochasticB,StochasticC), sat in saturations
        for bits in (0,3)
            rm = variant(2,UInt8(bits))
            p = Projection(rm,sat)
            for x in (0.0,-0.0,NaN,Inf,-Inf,floatmax(Float64),-floatmax(Float64))
                @assert p(f,x) === f(x,RoundNearest,sat)
            end
            for x in (step/4,Float32(step/4))
                away = stochastic_reference(variant,Float64(x)/step,2,bits)
                @assert p(f,x) === f(away ? step : 0.0)
                expected = !away ? f(0.0) : is_signed(f) ? f(-step) :
                           sat === SatNone ? f(NaN) : f(0.0)
                @assert f(-x,rm,sat) === expected
            end
            for v in values
                isfinite(v) && (@assert p(f,v) === f(v))
            end
        end
    end
    true
end

@testset "Stochastic rounding and saturation across all binary grids" begin
    for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        @test check_stochastic_grid(Binary(k,p,s,d))
    end
end

# Exhaust every sample at its decision boundary and the adjacent Float64s.
# Scaling by a power of two is exact here. Keep the oracle in the integer
# form of the draft rather than comparing to the kernel's threshold.
function check_sample_boundaries(variant,n)
    scale = 1 << n
    for bits in 0:scale-1
        mode = variant(n,bits)
        threshold = (scale-bits-(variant === StochasticA ? 0.0 : 0.5))/scale
        for r in (prevfloat(threshold),threshold,nextfloat(threshold))
            r >= 1 && continue
            z = r*scale
            away = variant === StochasticA ? floor(Int,z)+bits >= scale :
                   variant === StochasticB ? floor(Int,2z)+2bits+1 >= 2scale :
                   round(Int,z,RoundNearest)+bits >= scale
            @assert Float3109s._increment(mode,r,1,false) == away (variant,n,bits,r)
        end
    end
    true
end

@testset "Every stochastic sample through 16 bits" begin
    for variant in (StochasticA,StochasticB,StochasticC), n in 0:16
        @test check_sample_boundaries(variant,n)
    end
end

# Exercise the specialized exponent extraction against the defining formula.
function check_projection_scale(p, b, mode)
    for e in (-1074, -1022, 1-b, 2-b, 0, b-1, 1023)
        a = ldexp(1.0, e)
        for x in (prevfloat(a), a, nextfloat(a), 1.5a, floatmax(Float64))
            iszero(x) && continue
            k = max(exponent(x), 1-b)
            scaled = ldexp(x, p-1-k)
            whole = floor(Int, scaled)
            m = ((k+b-1) << (p-1)) + whole
            r = scaled - whole
            up = mode === RoundNearest ? (r > 0.5 || (r == 0.5 && isodd(m))) : r > 0
            @assert Float3109s._magnitude_index(x,p,b,false,mode) == m+up (p,b,x,mode)
        end
    end
    true
end

@testset "Projection scaling and parity" begin
    for k in 3:8, p in 1:k-1, signed in (0,1), mode in (RoundNearest,RoundUp)
        @test check_projection_scale(p, 1 << (k-p-signed), mode)
    end
end
