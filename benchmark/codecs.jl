include("measure.jl")

@noinline function sparse(table,c)
    total = 0f0
    @inbounds for i in 1:17:length(c)
        total += payload(table[Int(c[i])+1])
    end
    total
end
payload(v::Valum) = valueof(v)
payload(x::Float32) = x

@noinline function repeated_sum(v)
    result = 0f0
    for _ in 1:8
        y = sum(valueof,v)
        Base.donotdelete(y)
        result += y
    end
    result
end

function runbench(f::F,n,label) where F
    c = rand(MersenneTwister(42),0x00:UInt8(length(decodedview(f))-1),n)
    w = UInt16.(c)
    ds = Datum.(Ref(f),c)
    vs = collect(decodedview(ds))
    x = valueof.(vs)
    dst,raw,wide = similar(x),similar(c),similar(w)
    d,v = similar(ds),similar(vs)
    table = decodedview(f)
    rawtable = Float3109s._table(f)
    measure(label,n,[
        "encode8" => () -> encode!(raw,f,x),
        "encode16" => () -> encode!(wide,f,x),
        "decode8" => () -> decode!(dst,f,c),
        "decode16" => () -> decode!(dst,f,w),
        "encode_typed" => () -> encode!(d,vs),
        "decode_typed" => () -> decode!(v,ds),
        "sum_codes" => () -> sum(codeof,encodedview(vs)),
        "sum_raw" => () -> sum(valueof,decodedview(f,c)),
        "sum_typed" => () -> sum(valueof,decodedview(ds)),
        "sum_snapshot" => () -> sum(valueof,vs),
        "materialize_sum" => () -> sum(valueof,decode!(v,ds)),
        "eight_stream" => () -> repeated_sum(decodedview(ds)),
        "eight_snapshot" => () -> repeated_sum(decode!(v,ds)),
        "sparse_view" => () -> sparse(table,c),
        "sparse_table" => () -> sparse(rawtable,c),
    ])
end

println(stderr,(VERSION,Base.libllvm_version,Sys.CPU_NAME,Threads.nthreads()))
println("format,n,operation,ns_per_input,bytes")
for k in 3:8, p in 1:k-1, s in (SIGNED,UNSIGNED), d in (FINITE,EXTENDED)
    label = string(k,"p",p,s===SIGNED ? "s" : "u",d===FINITE ? "f" : "e")
    isempty(ARGS) || label in ARGS || continue
    for n in (33,2048,262144)
        runbench(Binary(k,p,s,d),n,label)
    end
end
