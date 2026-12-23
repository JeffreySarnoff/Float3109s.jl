@testset "Exact conversion and cache" begin
    f = Binary(4,2,SIGNED,FINITE)
    g = Binary(5,2,UNSIGNED,EXTENDED)
    codes = UInt8[0,1,2,3,4,5,6,7,8]
    expected = encode!(similar(codes),g,valueof.(decodedview(f,codes)))
    tasks = [Threads.@spawn transcode!(similar(codes),g,f,codes) for _ in 1:8]
    @test all(t -> fetch(t)==expected,tasks)
    @test Float3109s._pair_table(f,g) === Float3109s._pair_table(f,g)
    for S in (UInt8,UInt16), T in (UInt8,UInt16)
        raw = S.(codes)
        src = Datum.(Ref(f),raw)
        dst = zeros(T,length(src))
        out = Datum.(Ref(g),dst)
        @test transcode!(dst,typeof(g),typeof(f),raw) === dst
        @test dst == expected
        @test transcode!(out,src) == Datum.(Ref(g),expected)
        @test encode!(out,decodedview(src)) == Datum.(Ref(g),expected)
        @test encode!(dst,f,decodedview(src)) == raw
        @test transcode!(dst,f,f,raw) == raw
        fill!(dst,5)
        raw[end] = 9 # negative in a signed source
        @test_throws DomainError transcode!(dst,g,f,raw)
        @test all(==(5),dst)
        raw[end] = S === UInt8 ? 0x10 : 0x0100
        @test_throws DomainError transcode!(dst,g,f,raw)
        @test_throws DomainError transcode!(dst,f,f,raw)
        @test all(==(5),dst)
    end
    @test_throws ArgumentError transcode!(codes,g,f,codes)
    @test_throws DimensionMismatch transcode!(UInt8[],g,f,codes)
    @test isempty(transcode!(UInt8[],g,f,UInt8[]))
    @test_throws ArgumentError transcode!(similar(codes),Binary(9,1,SIGNED,FINITE),f,codes)
    @test_throws DomainError transcode!(UInt8[0],f,g,UInt8[30]) # infinity
end

# Compare every possible table entry with independently enumerated datum sets.
# Specialize only on the target to keep the number of compiled methods bounded.
function check_targets(g,sets)
    vals = datum_values(Int(bitwidth(g)),Int(precisionof(g)),is_signed(g),is_extended(g))
    inverse = Dict(x=>UInt16(i-1) for (i,x) in enumerate(vals))
    for (j,src) in enumerate(sets)
        a = Float3109s._build_pair(src,g)
        M = Float3109s
        route = all(i -> a[i] == i-1,eachindex(src)) ? M._identical :
                all(i -> a[i] < 256,eachindex(src)) ? M._embedding : M._partial
        @test M._relations[j,M._tableindex(g)] == route
        @test all(i -> a[i]==get(inverse,Float64(src[i]),0x0100),eachindex(src))
        @test all(==(0x0100),@view a[length(src)+1:end])
    end
end
@testset "All 11,664 conversion tables" begin
    formats = [Binary(k,p,s,d) for k in 3:8 for p in 1:k-1 for s in (UNSIGNED,SIGNED) for d in (FINITE,EXTENDED)]
    sets = [Float32.(datum_values(Int(bitwidth(f)),Int(precisionof(f)),is_signed(f),is_extended(f))) for f in formats]
    M = Float3109s
    @test map(r -> count(==(r),M._relations),instances(M._Relation)) == (110,1269,10285)
    for g in formats
        check_targets(g,sets)
    end
end

@testset "Register conversion boundaries" begin
    for k in 3:4
        f = Binary(k,2,SIGNED,FINITE)
        g = Binary(8,4,SIGNED,EXTENDED)
        full = decodedview(f)
        @test transcode!(zeros(UInt8,length(full)),g,full) ==
              encode!(zeros(UInt8,length(full)),g,valueof.(full))
        @test_throws DimensionMismatch encode!(UInt8[],f,full)
        @test_throws DomainError transcode!(zeros(UInt8,256),f,decodedview(g))
        for n in 0:65
            c = UInt8.(mod.(0:n-1,1<<k))
            x = valueof.(decodedview(f,c))
            @test sum(codeof,encodedview(f,x)) === sum(c)
            y = encode!(similar(c),g,x)
            @test transcode!(similar(c),g,f,c) == y
            @test transcode!(Vector{Datum{typeof(g)}}(undef,n),Datum.(Ref(f),c)) == Datum.(Ref(g),y)
        end
        dst = fill(0x5a,33)
        for pos in 1:33, invalid in (UInt8(1<<k),0x80,0xff)
            c = zeros(UInt8,33)
            c[pos] = invalid
            @test_throws DomainError transcode!(dst,g,f,c)
            @test all(==(0x5a),dst)
        end
        for pos in 1:33
            c = zeros(UInt8,33)
            c[pos] = (1<<(k-1))+1
            @test_throws DomainError transcode!(dst,Binary(8,4,UNSIGNED,FINITE),f,c)
            @test all(==(0x5a),dst)
        end
    end
end

@testset "Typed conversions" begin
    f = Binary(4,2,SIGNED,FINITE)
    g = Binary(8,4,SIGNED,EXTENDED)
    u = Binary(5,2,UNSIGNED,EXTENDED)
    for (a,b) in ((f,g),(Binary(3,1,SIGNED,EXTENDED),Binary(3,2,SIGNED,EXTENDED)))
        vs = collect(decodedview(a))
        ds = encode.(vs)
        expected = b.(valueof.(vs))
        @test isequal(transcode!(similar(expected),vs),expected)
        @test transcode!(similar(ds,Datum{typeof(b)}),ds) == encode.(expected)
        @test isequal(transcode.(Ref(b),vs),expected)
        @test transcode.(Ref(b),ds) == encode.(expected)
        @test transcode!(UInt8[0],b,a,UInt16[1]) == [codeof(encode(expected[2]))]
    end
    vs = [f(0f0),f(-1f0)]
    out = fill(u(1f0),2)
    @test_throws DomainError transcode!(out,vs)
    @test all(==(1),out)
    @test_throws DomainError transcode(u,last(vs))
    @test_throws DomainError transcode(u,encode(last(vs)))
    @test_throws ArgumentError transcode!(out,out)
    @test_throws MethodError encode!(encode.(out),vs)
    @test_throws MethodError decode!(out,encode.(vs))
    @test_throws DomainError transcode!(UInt8[0],g,f,UInt16[256])
end
