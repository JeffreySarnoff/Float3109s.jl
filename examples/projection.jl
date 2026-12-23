using Float3109s

let f = Binary(4,2,SIGNED,FINITE), g = Binary(8,4,SIGNED,EXTENDED)
    d = Datum(f,0x04)
    v = f(1f0)
    @assert decode(d) === v && encode(v) === d
    @assert codeof(d) === 0x04 && valueof(v) === 1f0
    @assert f(1.125f0,RoundNearest,SatFinite) === v
    @assert valueof(f(1.125f0,RoundUp,SatFinite)) === 1.5f0
    @assert valueof(decode(transcode(g,d))) === 1f0
end
