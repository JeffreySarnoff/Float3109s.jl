@testset "Read-only decoded vectors and sums" begin
    for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        f = Binary(k,p,s,d)
        table = decodedview(f)
        codes = UInt8.(0:(1<<k)-1)
        values = decode.(Ref(f),codes)
        @test table isa AbstractVector{Valum{typeof(f)}}
        @test isequal(table,values)
        @test isequal(collect(decodedview(typeof(f))),values)
        @test isnan(sum(valueof,table))
        @test_throws BoundsError table[0]
        @test_throws BoundsError table[end+1]
        # One nonzero entry exercises every code without reduction-order error.
        buf = zeros(UInt8,65)
        v = decodedview(f,buf)
        @test sum(valueof,v) === 0f0
        for (i,c) in enumerate(codes)
            j = mod1(i,64)
            buf[j] = c
            @test isequal(sum(valueof,v),values[i])
            buf[j] = 0
        end
        buf[end] = 1
        @test v[end] === values[2]
        @test sum(valueof,v) === valueof(values[2])
        @test collect(v) == decode.(Ref(f),buf)
        if k < 8
            buf[end] = UInt8(1<<k)
            @test_throws DomainError v[end]
            @test_throws DomainError sum(valueof,v)
            @test_throws DomainError collect(v)
        end
    end
    for k in (3,4,5,8), T in (UInt8,UInt16)
        f = Binary(k,2,UNSIGNED,FINITE)
        for n in 0:65
            c = fill(T(1),n)
            v = decodedview(typeof(f),c)
            data = decodedview(Datum.(Ref(f),c))
            @test sum(valueof,v) === n*valueof(decode(f,1))
            @test sum(valueof,data) === sum(valueof,v)
            @test collect(data) == copy(v)
        end
        c = fill(T(2),65)
        v = decodedview(f,c)
        @test sum(valueof,v;dims=1) == sum(valueof,collect(v);dims=1)
        @test sum(valueof,v;init=1f0) == sum(valueof,collect(v);init=1f0)
        resize!(c,0)
        @test isempty(v) && sum(valueof,v) === 0f0
    end
    f = Binary(4,2,SIGNED,FINITE)
    @test_throws Base.CanonicalIndexError setindex!(decodedview(f),1f0,1)
    @test_throws Base.CanonicalIndexError setindex!(decodedview(f,UInt8[0]),1f0,1)
    t = copy(decodedview(f))
    t[1] = f(3f0)
    @test decodedview(f)[1] === f(0f0)
    @test_throws DomainError sum(valueof,decodedview(f,UInt16[0x0100]))
    @test_throws ArgumentError decodedview(Binary(9,1,SIGNED,FINITE))
end

@testset "Live inverses and disjoint destinations" begin
    f = Binary(4,2,SIGNED,FINITE)
    x = Float32[-0.0,1.0]
    c = UInt16[0,4]
    ds,vs = collect(encodedview(f,x)),collect(decodedview(f,c))
    a,b = encodedview(decodedview(ds)),decodedview(encodedview(vs))
    @test collect(a) == ds && collect(b) == vs
    @test_throws Base.CanonicalIndexError setindex!(a,ds[2],1)
    @test_throws Base.CanonicalIndexError setindex!(b,vs[2],1)
    @test_throws ArgumentError encode!(ds,decodedview(ds))
    @test_throws ArgumentError decode!(vs,encodedview(vs))
    @test_throws ArgumentError encode!(c,f,decodedview(f,c))
    @test_throws DimensionMismatch encode!(similar(ds,0),vs)
    @test_throws DimensionMismatch decode!(vs,similar(ds,0))
    ds[1],vs[1] = ds[2],vs[2]
    @test a[1] === ds[2] && b[1] === vs[2]
    @test decode!(similar(vs),encodedview(vs)) == vs
    @test decode!(similar(vs),encodedview(f,x))[1] === f(0f0)
    r,t = encodedview(decodedview(f,c)),decodedview(encodedview(f,x))
    @test r[1] === Datum(f,0) && t[1] === f(0f0)
    c[1],x[1] = 256,1.125f0
    @test_throws DomainError (@inbounds r[1])
    @test_throws DomainError (@inbounds t[1])
    @test_throws DomainError decode!(vs,encodedview(f,x))
    @test_throws DomainError encode!(ds,decodedview(f,c))
    @test_throws DomainError decode!(vs,c)
    @test_throws DomainError encode!(ds,x)
    @test all(==(1),vs) && all(==(Datum(f,4)),ds)
end

@testset "Mapped snapshots" begin
    f = Binary(4,2,SIGNED,FINITE)
    for n in (0,1,17,2048)
        xs = fill(f(1.5f0),n)
        @test sum(valueof,xs) === 1.5f0*n
        @test sum(codeof,encode.(xs)) === UInt64(n)*UInt64(5)
    end
end

@testset "Empty inverse views and keyword sums" begin
    f = Binary(4,2,SIGNED,FINITE)
    v = encodedview(f,Float32[])
    d = decodedview(f,UInt8[])
    @test sum(codeof,encodedview(d)) === UInt64(0)
    @test sum(valueof,decodedview(v)) === 0f0
    @test sum(codeof,v;dims=1) == UInt64[0]
    @test sum(valueof,d;dims=1) == Float32[0]
    @test sum(codeof,v;init=3) == 3
    @test sum(valueof,d;init=1f0) == 1f0
end
