# Independently enumerate each significand in increasing exponent order.
function datum_values(k,p,signed,extended)
    q = 1 << (p-1)
    b = 1 << (k-p-signed)
    v = Float64[ldexp(Float64(s),2-p-b) for s in 0:q-1]
    for e in 1-b:b-1, s in q:2q-1
        push!(v,ldexp(Float64(s),e+1-p))
    end
    if signed
        extended && (v[end] = Inf)
        return vcat(v,NaN,-v[2:end])
    end
    v[end] = NaN
    extended && (v[end-1] = Inf)
    v
end

function check_codec(f::F,values) where F
    for (T,U) in ((Datum{F},UInt8),(Valum{F},Float32))
        @test isbitstype(T) && sizeof(T) == sizeof(U) && fieldoffset(T,1) == 0
        @test Base.datatype_alignment(T) == Base.datatype_alignment(U)
        @test Base.elsize(Vector{T}) == sizeof(U) && stride(Vector{T}(undef,2),1) == 1
    end
    c = UInt8.(0:length(values)-1)
    x = Float32.(values)
    ds = Datum.(Ref(f),c)
    vs = collect(decodedview(f))
    for (i,y) in enumerate(values)
        d,v = ds[i],vs[i]
        @test valueof(v) === x[i] && Float64(v) === y
        @test encode(v) === encode(F,y) === encode(f,x[i]) === d
        @test decode(d) === decode(F,i-1) === f(y) === v
        @test decode(encode(v)) === v && encode(decode(d)) === d
    end
    @test encode!(similar(ds),vs) == ds == encode!(similar(ds),x)
    @test isequal(decode!(similar(vs),ds),vs)
    for T in (UInt8,UInt16)
        a = T.(c)
        @test isequal(decode!(similar(vs),a),vs)
        @test encode!(similar(a),F,x) == c
        @test reinterpret(UInt32,decode!(similar(x),f,a)) == reinterpret(UInt32,x)
    end
    @test all(z -> iszero(reinterpret(UInt32,z) & 0xffff),x)
end

@testset "12,288 canonical codes" begin
    for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        check_codec(Binary(k,p,s,d),datum_values(k,p,s===SIGNED,d===EXTENDED))
    end
    @test reinterpret(UInt32,valueof(decode(Binary(8,1,UNSIGNED,FINITE),1))) == 0x00400000
end

@testset "Special values and exact boundaries" begin
    f = Binary(8,4,SIGNED,EXTENDED)
    @test (@inferred encode(typeof(f),2f0)) === Datum(f,0x48)
    @test (@inferred decode(typeof(f),0x48)) === f(2f0)
    @test decode(f,0x7f) === f(Inf32) && decode(f,0xff) === f(-Inf32)
    @test isnan(decode(f,0x80))
    @test valueof(decode(Binary(8,4,SIGNED,FINITE),0x7f)) === 240f0
    for x in (240f0,-240f0,nextfloat(1f0),prevfloat(1f0))
        @test_throws DomainError encode(f,x)
    end
    for tag in (FINITE,EXTENDED)
        u = Binary(8,1,UNSIGNED,tag)
        @test encode(u,2.0^-127) === Datum(u,1)
        @test_throws DomainError u(-2.0^-127)
    end
end

@testset "SIMD table coverage" begin
    M = Float3109s
    populated(t,i) = i <= length(t) && !isempty(t[i])
    for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        f = Binary(k,p,s,d)
        i = M._tableindex(f)
        packed = k > 3 && (M._use_registers(f,false) || M._use_registers(f,true))
        @test populated(M._packed_forward,i) == packed
        @test populated(M._hashed,i) == M._register_check(f)
        @test populated(M._shuffle_tables,i) == M._register_write(f)
    end
end

@testset "Four-bit packed lanes and scalar tails" begin
    for p in 1:3, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
        f = Binary(4,p,s,d)
        reference = Float32.(datum_values(4,p,s===SIGNED,d===EXTENDED))
        # Alternate halves and rotate the starting code through every lane.
        codes = UInt8[localcode + half for localcode in 0:7 for half in (0,8)]
        for offset in 0:15
            c = repeat(circshift(codes,offset),3)[1:32+offset]
            expected = reference[Int.(c) .+ 1]
            ds = Datum.(Ref(f),c)
            out = Vector{Valum{typeof(f)}}(undef,length(c))
            @test reinterpret(UInt32,decode!(out,ds)) == reinterpret(UInt32,expected)
            for raw in (c,UInt16.(c))
                @test reinterpret(UInt32,decode!(similar(expected),f,raw)) == reinterpret(UInt32,expected)
            end
            # Small finite grid points sum exactly in Float32.
            finite = isfinite.(expected)
            clean = ifelse.(finite,c,0x00)
            total = sum(expected[finite])
            @test sum(valueof,decodedview(f,clean)) === total
            @test sum(valueof,decodedview(Datum.(Ref(f),clean))) === total
        end
    end
end
