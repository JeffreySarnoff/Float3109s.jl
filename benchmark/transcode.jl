include("measure.jl")

@noinline function chain(d,n)
    for _ in 1:n
        d = encode(decode(d))
    end
    d
end

function runpair(f::F,g::G,n,label) where {F,G}
    pool = [x for x in decodedview(f) if any(y -> isequal(y,x),decodedview(g))]
    vs = rand(MersenneTwister(54),pool,n)
    ds = encode.(vs)
    codes = codeof.(ds)
    values = valueof.(vs)
    d = Vector{Datum{G}}(undef,n)
    v = Vector{Valum{G}}(undef,n)
    out = similar(codes)
    work = similar(ds)
    cold = @timed transcode!(d,ds)
    @assert d == transcode.(Ref(g),ds)
    @assert isequal(transcode!(v,vs),decode.(d))
    println(stderr,(label,n,cold.time,cold.compile_time,cold.bytes))
    measure(label,n,[
        "chain" => () -> chain(first(ds),n),
        "typed_codes" => () -> transcode!(d,ds),
        "typed_values" => () -> transcode!(v,vs),
        "raw_codes" => () -> transcode!(out,g,f,codes),
        "once_checked" => () -> encode!(work,values),
        "once_construct" => () -> encode!(work,f.(values)),
        "eight_checked" => () -> repeat_checked!(work,values),
        "eight_construct" => () -> repeat_checked!(work,f.(values)),
    ])
end

function repeat_checked!(dst,x)
    for _ in 1:8
        Base.donotdelete(encode!(dst,x))
    end
    dst
end

println("pair,n,operation,ns_per_input,bytes")
for (label,f,g) in (("identity",Binary(3,1,SIGNED,EXTENDED),Binary(3,2,SIGNED,EXTENDED)),
                    ("embedding",Binary(4,2,SIGNED,FINITE),Binary(8,4,SIGNED,EXTENDED)),
                    ("partial",Binary(8,4,SIGNED,EXTENDED),Binary(4,2,SIGNED,FINITE)))
    for n in (33,2048,262144)
        runpair(f,g,n,label)
    end
end
println(stderr,"Cached mappings: ",count(s -> !isnothing(s.table),Float3109s._pairs))
