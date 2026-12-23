const modes = (RoundNearest,RoundNearestTiesAway,RoundDown,RoundUp,RoundToZero,RoundToOdd)
const saturations = (SatFinite,SatPropagate,SatNone)
function checkformat(f::Binary{K,P}) where {K,P}
    values = datum_values(Int(K),Int(P),is_signed(f),is_extended(f))
    for (i,v) in enumerate(values), x in (Float32(v),v), rm in modes, sat in saturations
        expected = isinf(x) && sat === SatFinite ? i-2 : i-1
        @assert codeof(encode(f(x,rm,sat))) == expected (f,i,x,rm,sat)
    end
    pos = filter(x->x>=0 && isfinite(x),values)
    for i in 1:length(pos)-1
        l,h = Float64(pos[i]),Float64(pos[i+1])
        midpoint = (l+h)/2
        for x in (prevfloat(midpoint),midpoint,nextfloat(midpoint)), sign in (1,-1)
            sign<0 && is_unsigned(f) && continue
            up = (x>midpoint) || (x==midpoint && isodd(i-1))
            choosehigh = (up,x>=midpoint,sign<0,sign>0,false,iseven(i-1))
            for (rm,hi) in zip(modes,choosehigh), sat in saturations
                @assert valueof(f(sign*x,rm,sat)) == sign*(hi ? h : l) (f,x,rm,sat)
            end
        end
    end
    # Independently select the expected endpoint or exceptional value.
    finite = filter(isfinite,values)
    lo,hi = extrema(finite)
    for x in (floatmax(Float64),-floatmax(Float64),nextfloat(0.0),-nextfloat(0.0),
              Inf,-Inf,NaN,-0.0), rm in modes, sat in saturations
        y = f(x,rm,sat)
        expected = extreme_value(x,rm,sat,lo,hi,pos[2],is_extended(f))
        @assert valueof(y) === Float32(expected) (f,x,rm,sat)
        @assert codeof(encode(y)) == findfirst(isequal(expected),values)-1 (f,x,rm,sat)
    end
    true
end

function extreme_value(x,rm,sat,lo,hi,step,extended)
    isnan(x) && return NaN
    iszero(x) && return 0.0
    negative = x < 0
    inward = rm === RoundToZero || rm === (negative ? RoundUp : RoundDown)
    if abs(x) < step
        away = rm === RoundToOdd || rm === (negative ? RoundDown : RoundUp)
        away || return 0.0
        !negative && return step
        lo < 0 && return -step
    end
    endpoint = negative ? lo : hi
    infinity = extended && (!negative || lo < 0) ? copysign(Inf,x) : NaN
    sat === SatFinite && return endpoint
    if sat === SatPropagate
        return isinf(x) && isinf(infinity) ? infinity : endpoint
    end
    isfinite(x) && inward ? endpoint : infinity
end

@testset "Projection" begin
    for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        @test checkformat(Binary(k,p,s,d))
    end
    f = Binary(4,2,SIGNED,FINITE)
    g = Binary(4,2,SIGNED,EXTENDED)
    u = Binary(4,2,UNSIGNED,EXTENDED)
    @test_throws DomainError encode(f,1.125f0)
    @test f(1.125f0,RoundNearest,SatFinite) === decode(f,0x04)
    @test valueof(f(1.25,RoundNearest,SatFinite)) == 1
    @test valueof(f(1.25,RoundNearestTiesAway,SatFinite)) == 1.5
    @test valueof(f(prevfloat(3.5),RoundNearest,SatNone)) == 3
    @test isnan(valueof(f(3.5,RoundNearest,SatNone)))
    @test valueof(f(4.0,RoundDown,SatNone)) == 3
    @test isnan(valueof(f(Inf,RoundDown,SatNone)))
    @test valueof(g(4.0,RoundNearest,SatPropagate)) == 2
    @test valueof(g(Inf,RoundNearest,SatPropagate)) == Inf
    @test valueof(g(4.0,RoundNearest,SatNone)) == Inf
    @test valueof(u(-1.0,RoundUp,SatNone)) == 0
    @test isnan(valueof(u(-1.0,RoundDown,SatNone)))
    @test isnan(valueof(u(-Inf,RoundUp,SatNone)))
    @test valueof(u(-Inf,RoundUp,SatPropagate)) == 0
end

@testset "Double rounding" begin
    f = Binary(4,2,SIGNED,FINITE)
    @test f(1.25 + 2.0^-30,RoundNearest,SatFinite) === f(1.5)
    @test f(1.25f0 + 2f0^-30,RoundNearest,SatFinite) === f(1.0)
end
