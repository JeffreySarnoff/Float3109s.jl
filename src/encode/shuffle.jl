const _B16 = NTuple{16,VecElement{UInt8}}
@inline _shuffle16(t,i) = Base.llvmcall(("""
declare <16 x i8> @llvm.x86.ssse3.pshuf.b.128(<16 x i8>, <16 x i8>)
define <16 x i8> @entry(<16 x i8> %t, <16 x i8> %i) alwaysinline {
 %r = call <16 x i8> @llvm.x86.ssse3.pshuf.b.128(<16 x i8> %t,<16 x i8> %i)
 ret <16 x i8> %r
}
""","entry"),_B16,Tuple{_B16,_B16},t,i)

@inline _lanes16(fn) = ntuple(fn,Val(16))
const _U64x2 = NTuple{2,VecElement{UInt64}}
# Sum unsigned bytes in two groups of eight via differences from zero.
@inline _add_bytes(acc,codes) = Base.llvmcall(("""
declare <2 x i64> @llvm.x86.sse2.psad.bw(<16 x i8>, <16 x i8>)
define <2 x i64> @entry(<2 x i64> %acc, <16 x i8> %codes) alwaysinline {
 %v = call <2 x i64> @llvm.x86.sse2.psad.bw(<16 x i8> %codes,<16 x i8> zeroinitializer)
 %r = add <2 x i64> %acc, %v
 ret <2 x i64> %r
}
""","entry"),_U64x2,Tuple{_U64x2,_B16},acc,codes)

# Hash a block to at most 32 entries. VPSHUFB uses the low nibble,
# and the fifth bit selects the second register for wider layouts.
@noinline function _shuffle_codes(dst,f,src,::Val{Sum}) where Sum
    (Base.@cpu_supports x86_64 avx2) || error("AVX2 required")
    table = _shuffle_tables[_tableindex(f)]
    width,mul = _layout(f)
    @assert (Sum || sizeof(eltype(dst)) == 1) && length(table) == max(16,1<<width)
    stop = length(src) ÷ 16 * 16
    acc = (VecElement(UInt64(0)),VecElement(UInt64(0)))
    GC.@preserve table dst begin
        a = unsafe_load(Ptr{_B16}(pointer(table)))
        b = width == 5 ? unsafe_load(Ptr{_B16}(pointer(table,17))) : a
        for i in 1:16:stop
            x = _lanes16(j -> _value(@inbounds src[i+j-1]))
            idx = _lanes16(j -> VecElement(((_keybits(f,x[j])*mul) >> (32-width)) % UInt8))
            lo = _shuffle16(a,idx)
            hi = width == 5 ? _shuffle16(b,idx) : lo
            codes = _lanes16() do j
                r = ifelse(idx[j].value < 16,lo[j],hi[j])
                VecElement(ifelse(isnan(x[j]),_nanbyte(f),r.value))
            end
            if Sum
                acc = _add_bytes(acc,codes)
            else
                unsafe_store!(Ptr{_B16}(pointer(dst,i)),codes)
            end
        end
    end
    total = acc[1].value + acc[2].value
    @inbounds for i in stop+1:length(src)
        c = _bulk_code(f,_value(src[i]))
        if Sum
            total += c
        else
            dst[i] = _storecode(eltype(dst),c)
        end
    end
    Sum ? total : dst
end
