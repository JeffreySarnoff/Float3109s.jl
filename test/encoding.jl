@testset "Encoded views, sums and byte shuffles" begin
    for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        f = Binary(k,p,s,d)
        c = UInt8.(0:(1<<k)-1)
        x = valueof.(decodedview(f,c))
        v = encodedview(f,x)
        u = encodedview(collect(decodedview(f)))
        @test v isa AbstractVector{Datum{typeof(f)}}
        @test sum(codeof,v) === UInt64(sum(c)) === sum(codeof,u)
        @test codeof.(collect(v)) == c == codeof.(copy(u))
        @test all(i -> codeof(v[i]) == c[i] == codeof(u[i]),eachindex(c))
        @test encode!(similar(c),f,decodedview(f,c)) == c
        @test encode!(similar(c),f,decodedview(f)) == c
        x[1] = -0f0
        @test codeof(v[1]) == 0 && sum(codeof,v) == sum(c)
        x[1] = reinterpret(Float32,0xff800001)
        @test codeof(v[1]) == codeof(encode(f,NaN32))
        @test sum(codeof,v) == sum(c)+codeof(v[1])
        x[1] = nextfloat(1f0)
        @test_throws DomainError codeof(v[1])
        @test_throws DomainError sum(codeof,v)
        @test_throws DomainError collect(v)
        if k <= 4
            for n in 0:49
                codes = UInt8.(mod.(0:n-1,1<<k))
                values = collect(decodedview(f,codes))
                @test codeof.(collect(encodedview(values))) == codes
                @test encode!(similar(codes),f,valueof.(values)) == codes
            end
        end
    end
    f = Binary(8,2,UNSIGNED,FINITE)
    x = Float32[0,1,2]
    v = encodedview(f,x)
    @test sum(codeof,v;dims=1) == sum(codeof,collect(v);dims=1)
    @test sum(codeof,v;init=3) == sum(codeof,collect(v);init=3)
    @test_throws Base.CanonicalIndexError setindex!(v,0x01,1)
    @test_throws BoundsError v[0]
    empty!(x)
    @test isempty(v) && sum(codeof,v) === UInt64(0)
    @test_throws ArgumentError encodedview(Binary(9,1,SIGNED,FINITE),x)
    # One byte beyond the largest guaranteed-safe UInt32 reduction.
    n = Int(typemax(UInt32) ÷ 255)+1
    fill!(resize!(x,n-1),NaN32)
    @test sum(codeof,v) === UInt64(typemax(UInt32))
    push!(x,NaN32)
    @test sum(codeof,v) == UInt64(255)*n
    @test sum(codeof,encodedview(fill(f(NaN32),n))) == UInt64(255)*n
end

@testset "Batch tails and large signed grid" begin
    for k in 3:4, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        f = Binary(k,p,s,d)
        for n in 0:65
            c = UInt8.(mod.(0:n-1,1<<k))
            expected = valueof.(decode.(Ref(f),c))
            @test isequal(decode!(similar(expected),f,c),expected)
            @test encode!(similar(c),f,expected) == c
        end
    end
    f = Binary(8,7,SIGNED,EXTENDED)
    c = repeat(collect(0x00:0xff),1024)
    @test isequal(decode!(zeros(Float32,length(c)),f,c),valueof.(decode.(Ref(f),c)))
end

@testset "Packed validation and register tails" begin
    for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        f = Binary(k,p,s,d)
        special = repeat(Float32[-0f0,NaN32,-NaN32,reinterpret(Float32,0x7f800001)],5)
        expected = codeof.(encode.(Ref(f),special))
        @test encode!(similar(expected),f,special) == expected
        # The perturbed value shares the prefix of a valid datum.
        bad = fill(0f0,17)
        bad[9] = nextfloat(1f0)
        bad[end] = nextfloat(0f0)
        dst = fill(0x5a,17)
        err = try
            encode!(dst,f,bad)
            nothing
        catch e
            e
        end
        @test err isa DomainError && err.val === bad[9]
        @test all(==(0x5a),dst)
        k <= 5 || continue
        for T in (UInt8,UInt16)
            for n in (0,1,7,8,9,15,16,17,31,32,33,39)
                codes = T.(mod.(0:n-1,1<<k))
                values = valueof.(decode.(Ref(f),codes))
                out = similar(values)
                decode!(out,f,codes)
                @test reinterpret(UInt32,out) == reinterpret(UInt32,values)
                data = Datum.(Ref(f),codes)
                @test isequal(valueof.(decode!(Vector{Valum{typeof(f)}}(undef,n),data)),values)
                @test encode!(similar(data),values) == data
                @test encode!(similar(codes),f,values) == codes
            end
            invalid = zeros(T,17)
            invalid[8] = T === UInt16 ? 0x0100 : UInt8(1<<k)
            out = ones(Float32,17)
            @test_throws DomainError decode!(out,f,invalid)
            @test all(isone,out)
        end
        for lane in 1:17
            src = zeros(Float32,17)
            src[lane] = is_unsigned(f) ? -1f0 : nextfloat(1f0)
            out = fill(0x5a,17)
            @test_throws DomainError encode!(out,f,src)
            @test all(==(0x5a),out)
        end
    end
end

@testset "Batch code range reduction" begin
    for k in 3:8, T in (UInt8,UInt16)
        k == 8 && T === UInt8 && continue
        f = Binary(k,1,SIGNED,FINITE)
        codes = fill(T((1<<k)-1),257)
        out = zeros(Float32,length(codes))
        @test isequal(decode!(out,f,codes),valueof.(decode.(Ref(f),codes)))
        for pos in (1,128,257)
            saved = codes[pos]
            codes[pos] = T(1<<k)
            fill!(out,1f0)
            @test_throws DomainError decode!(out,f,codes)
            @test all(isone,out)
            codes[pos] = saved
        end
    end
end
