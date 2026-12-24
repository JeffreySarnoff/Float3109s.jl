#import "visual.typ": *
#show: book
#let jump(n,t) = link((page:n,x:0pt,y:0pt))[#text(weight:"bold")[#folio(n)   /   #t]]
#section[Float3109s.jl  ·  Julia software design][A maintainer’s guide to carrying format information through Julia types, checking inputs once and selecting numerical kernels.]
#cols[
  #fig("01   /   Module dependencies · read downward")[
    #boxy(kind:3)[`Float3109s`   ·   one Julia module]
    #down
    #grid(columns:(1fr,1fr),gutter:7pt,
      boxy[Format descriptors and traits],boxy[Datum and Valum payloads])
    #down
    #boxy(kind:1)[Shared checks, bit operations and the canonical grid]
    #down
    #grid(columns:(1fr,1fr,1fr),gutter:7pt,
      boxy[Scalar codecs],boxy[Validation tables],boxy[Projection policies])
    #down
    #boxy(kind:1)[Batch loops, views, reductions and exact format conversion]
  ]
][
  #tag("Navigate by decision")
  #v(5pt)
  #jump(2,"Choose the concrete type")

  #jump(3,"Locate a precomputed table")

  #jump(4,"Prove exact membership")

  #jump(5,"Request a rounded result")

  #jump(6,"Choose who owns the data")

  #jump(7,"Validate a whole batch")

  #jump(8,"Trace an AVX2 register")

  #jump(9,"Convert across formats")

  #jump(10,"Fuse or materialize a sum")

  #jump(11,"Review and verify a change")
  #v(5pt)
  == How to read the source
  The entry file includes ordinary Julia files in dependency order within one module. SIMD.jl supplies the vector type for register operations.

  The running example uses signed finite (4, 2).

  #note[*Reading the diagrams.* Blue identifies inputs or operations, green marks established results and orange flags exceptions or choices. The Julia examples run in page order.]
]
#src("src/Float3109s.jl","Project.toml","test/runtests.jl")

#section[Where the format lives][The type parameter carries the format. A concrete vector stores only the payload of each element.]
#cols[
  #fig("02   /   From descriptor to storage")[
    #boxy(kind:3)[`f = Binary(4, 2, SIGNED, FINITE)`]
    #down
    #lane(([`Int16(4)`],[`Int16(2)`],[`SignedFormat`],[`FiniteFormat`]))
    #down
    #boxy(kind:1)[`F = typeof(f)`   ·   concrete subtype of `BinaryFormat`]
    #grid(columns:(1fr,1fr),gutter:12pt,down,down)
    #grid(columns:(1fr,1fr),gutter:12pt,
      [#boxy[`Datum{F}`  ·  UInt8]
       #v(6pt)
       #lane(("04","05","06","07"),kind:1)],
      [#boxy[`Valum{F}`  ·  Float32]
       #v(6pt)
       #lane(("1.0","1.5","2.0","3.0"),kind:1)])
  ]
  The type parameters travel with the vector element type. Four values in the signed finite (4, 2) grid occupy 4 or 16 payload bytes respectively. Vector headers are separate. `BinaryValue{F}` is a union for shared methods. Choose a concrete element type for dense storage.
][
  #sample("setup")
  == Specialize the loop
  Construct the descriptor outside a hot loop. Pass it to a method such as `kernel(f::F, xs) where {F<:Binary}`. Julia can specialize on the actual format even if it was chosen at runtime. `F()` reconstructs the zero-field instance from a typed input.

  == Two levels of validity
  `Binary` permits wider descriptions and unsigned full precision. The codecs require $3 <= K <= 8$ and $1 <= P < K$. Four tag combinations give 108 supported formats. The abstract `BinaryFormat` constructor alone checks neither bound.
]
#src("src/types/Binary.jl","src/types/Datum.jl","src/types/Valum.jl","src/types/values.jl")

#section[How a format selects its tables][Concrete parameters become small integer indices. The lookup needs no dictionary or per-element format tag.]
#cols[
  #fig("03   /   Signed finite (4, 2) · locate code 4")[
    #grid(columns:(94pt,1fr),align:horizon,row-gutter:6pt,
      [Width 3],lane(("P = 1","P = 2","—","—","—")),
      [Width 4],lane(("—","—","P = 1","P = 2","P = 3"),kind:(0,0,0,1,0)),
      [Pair slot],lane(("1","2","3","4","5"),kind:(0,0,0,1,0)))
    #down
    #boxy[Pair 4 occupies table positions 13 through 16]
    #down
    #lane(("13  ·  UF","14  ·  UE","15  ·  SF","16  ·  SE"),kind:(0,0,1,0))
    #down
    #flow(boxy[`_forward[15]`],boxy[Code 4 → index 5],boxy(kind:1)[`1.0f0`])
  ]
  Each pair orders unsigned finite, unsigned extended, signed finite and signed extended entries. Add one to the zero-based code only after checking its range. The full decoded view traverses each table in ascending code order.
][
  == One dense index
  For width $K$ and precision $P$, the pair slot is $i=(K-2)(K-1)/2-1+P$. With signed and extended flags $s,d in {0,1}$, the one-based table index is $4(i-1)+2s+d+1$.

  == Fixed payloads
  #grid(columns:(1fr,auto),row-gutter:3pt,
    [Forward values],[49,152 bytes],
    [Signed reverse keys],[125,952 bytes],
    [Direct validation],[1,513,472 bytes],
    [Packed, hash and shuffle],[1,680 bytes],
    [Pair classifications],[11,664 bytes],
    [*Total*],[*1,701,920 bytes*])
  #v(7pt)
  The reverse table shares a slot across signed domains. The forward grid distinguishes domains because reserved codes change. These totals omit array headers, references, generated code and lazy pair mappings.

  #note[*Julia detail.* `const` fixes an array binding. The contents remain mutable internally. Public read-only views keep clients from changing the grid through the interface.]
]
#src("src/types/Binary.jl","src/codec/tables.jl","src/encode/scalar.jl","src/encode/validation.jl")

#section[What a method can assume][A Julia method receiving a Valum can rely on a guarantee that a raw Float32 cannot provide.]
#cols[
  #fig("04   /   Three paths to a Datum · x is Float32")[
    #flow(boxy[`Datum(f, c)`],boxy[Check integer range],boxy(kind:1)[Narrow to UInt8])
    #v(10pt)
    #flow(boxy[`encode(f, x)`],boxy[Find candidate],boxy(kind:2)[Decode and check])
    #v(10pt)
    #flow(boxy[`encode(v)`],boxy[Find candidate],boxy(kind:1)[Already exact])
    #down
    #boxy(kind:3)[On success   ·   `Datum{F}(_trusted, code)`]
  ]
  #v(8pt)
  #fig("05   /   Signed finite (4, 2) · shared reverse key")[
    #flow(boxy[1.0   ·   0x3f800000],boxy[Candidate 4],boxy(kind:1)[Accept 1.0])
    #v(6pt)
    #flow(boxy[1.125   ·   0x3f900000],boxy[Candidate 4],boxy(kind:2)[Reject 1.125])
  ]
][
  == Why validate a table hit?
  The signed key uses the sign, exponent and leading $P-1$ fraction bits. Lower bits can change the input without changing that key. Unsigned formats compute the candidate arithmetically. Both raw paths must prove exactness.

  #sample("exact")
  Float64 must first survive a Float32 round trip, allowing NaN. A Valum stores positive zero for both zero signs and one canonical NaN. The unexported `_trusted` token lets internal constructors skip a redundant check.

  #note[*Equality.* Use `samedatum` for format and member identity across representations. Valum comparison follows Float32. Datum equality includes the format.]
]
#src("src/encode/scalar.jl","src/decode/scalar.jl","src/types/values.jl")

#section[How rounding enters the call][A Projection pairs rounding with saturation. The one-argument call `f(x)` still requires exact membership.]
#cols[
  #fig("06   /   Projection · finite, nonzero input")[
    #flow(boxy[Float32 or Float64],boxy[Scale in Float64],boxy[Lower grid index])
    #down
    #boxy[`roundof(p)` → decide whether to advance the magnitude index]
    #down
    #grid(columns:(1fr,1fr),gutter:8pt,boxy(kind:1)[In range → use code],boxy(kind:2)[Outside → use `satof(p)`])
    #down
    #boxy(kind:3)[Decode the selected code to a canonical Valum]
  ]
  #v(8pt)
  #fig("07   /   Signed finite (4, 2) · nearest, ties to even")[
    #flow(boxy[1.25 exactly],boxy[Tie → even code 4],boxy(kind:1)[1.0])
    #v(5pt)
    #flow(boxy[$1.25 + 2^(-30)$],boxy[Above midpoint],boxy(kind:1)[1.5])
  ]
][
  #sample("project")
  Converting `x` to Float32 first erases the small increment. Keeping the original Float64 allows a single rounding decision at target precision. Grid index parity also resolves ties at precision one.

  == Resolve exceptional values
  NaN and zero have canonical codes. Infinities skip rounding. `SatFinite` clamps. `SatPropagate` preserves a supported input infinity and clamps finite overflow. `SatNone` clamps inward finite overflow and otherwise selects the infinity of that sign when available, or NaN.

  == Supply stochastic samples
  Each of `StochasticA`, `StochasticB` and `StochasticC` takes a width up to 16 bits and an integer or vector. Select `p[i]` for a vector. A scalar policy reuses its sample.
]
#src("src/projection/modes.jl","src/projection/project.jl","test/projection.jl")

#section[Who owns a decoded value?][The grid is fixed. A read-only view can still return a different value when its source selects a different code.]
#cols[
  #fig("08   /   Signed finite (4, 2) · excerpt of the full view")[
    #grid(columns:(110pt,1fr),align:horizon,row-gutter:5pt,
      [Julia index],lane(("4","5","6","7","8")),
      [Stored code],lane(("3","4","5","6","7")),
      [`decodedview(f)`],lane(("0.75","1.0","1.5","2.0","3.0"),kind:1))
  ]
  #v(8pt)
  #fig("09   /   After assigning codes[1] = 5")[
    #grid(columns:(1fr,1fr),gutter:12pt,
      [#boxy[Caller’s code vector]
       #down
       #lane(("5","4","5"),kind:(2,0,0))
       #down
       #boxy[Live reads at indices 6, 5, 6]
       #down
       #lane(("1.5","1.0","1.5"),kind:(2,1,1))],
      [#boxy[Earlier `collect(live)`]
       #down
       #lane(("1.0","1.0","1.5"),kind:1)
       #v(17pt)
       #text(11.5pt)[The snapshot owns its Valum storage. Subsequent code edits have no path into this vector.]])
  ]
][
  #sample("live")
  == Read through the source
  `_DecodedView{F,C}` stores a descriptor and either `nothing` for the full grid or a code vector. An indexed read checks the current raw code. `encodedview` similarly checks a raw Float32 on access.

  == Cancel only a trusted inverse
  Starting with typed Datums, `encodedview(decodedview(ds))` can use an identity view. Starting with raw codes, the composed view must still reject an invalid code written after construction. Keep the source stable during traversal.
]
#src("src/codec/views.jl","src/decode/view.jl","src/encode/view.jl","test/views.jl")

#section[When a batch may start writing][A mutating call returns the destination. An invalid member must be detected before the first store.]
#cols[
  #fig("10   /   Checked encoding · 17 Float32 inputs")[
    #boxy(kind:3)[`encode!(dst, xs)`   ·   verify lengths, layout and disjoint storage]
    #down
    #grid(columns:(1fr,1fr,68pt),gutter:4pt,
      boxy[1–8   ·   1.5],boxy[9–16   ·   1.5],boxy(kind:2)[17   ·   1.125])
    #down
    #boxy[Reduce validity over the entire source before entering a write loop]
    #grid(columns:(1fr,1fr),gutter:10pt,
      [#down
       #boxy(kind:2)[Failure   ·   find first invalid input]
       #down
       #boxy(kind:2)[`DomainError`   ·   all codes still 4]],
      [#down
       #boxy(kind:1)[After correction   ·   all valid]
       #down
       #boxy(kind:1)[Write all 17 codes as 5]])
  ]
  For raw decoding, OR the codes and check the high bits once. Every UInt8 is valid for $K=8$. UInt16 still needs a range check before narrowing. Typed Datums already guarantee the range.
][
  #sample("batch")
  == Separate validation and writing
  A direct validation entry packs expected Float32 bits with a candidate code in the low byte. The check masks out the code and compares the remaining pattern against the entire input word, handling zero and NaN specially.

  The AVX2 validation path covers six three-bit formats. The write shuffle has its own eligibility test and needs a one-byte destination and at least 16 inputs. Other writes compute codes arithmetically.

  #note[Reject unequal lengths with `DimensionMismatch` and detected overlap with `ArgumentError`. Include the storage behind a view in the check.]
]
#src("src/codec/common.jl","src/encode/validation.jl","src/encode/batch.jl","test/encoding.jl")

#section[Inside a four-bit decode][Eight lanes share one packed table. The low three bits choose a word and the fourth bit chooses its half.]
#cols[
  #fig("11   /   Signed finite (4, 2) · eight lanes, left to right")[
    #let row(name,vals,k:0) = grid(columns:(88pt,1fr),align:horizon,text(11pt,name),lane(vals,kind:k))
    #let alt = (0,2,0,2,0,2,0,2)
    #row("Code",("4","12","5","13","6","14","7","15"),k:alt)
    #v(6pt)
    #row("Code & 7",("4","4","5","5","6","6","7","7"))
    #v(6pt)
    #row("Shift left",("0","16","0","16","0","16","0","16"),k:alt)
    #v(6pt)
    #row("Float32",("+1","−1","+1.5","−1.5","+2","−2","+3","−3"),k:1)
  ]
  #v(8pt)
  #fig("12   /   Register word 4 · hexadecimal halves")[
    #grid(columns:(1fr,1fr),gutter:3pt,boxy[High   ·   `3f80`],boxy(kind:2)[Low   ·   `bf80`])
    #down
    #grid(columns:(1fr,1fr),gutter:5pt,boxy(kind:1)[Shift 0, mask → `3f800000`],boxy(kind:1)[Shift 16, mask → `bf800000`])
    #v(9pt)
    Apply `0xffff0000` after shifting. Reinterpreting the bits reconstructs the exact value because every grid member has 16 low zero bits in its canonical Float32 representation.
  ]
][
  #sample("lanes")
  == How Julia reaches AVX2
  `_has_avx2()` uses a target-aware feature query where Julia provides it. A static guard keeps Julia 1.13 on the portable path. Width four selects register decoding on capable targets.

  SIMD.jl widens either carrier to `Vec{8,UInt32}`. `_permute8` uses `Base.llvmcall` for the AVX2 permutation. Both the index and the per-lane shift reuse the widened codes.

  == Keep pointer owners alive
  `GC.@preserve` holds the arrays across unsafe loads and stores. Complete blocks use vector operations. A scalar lookup covers any tail. Four-bit codes still occupy one UInt8 or UInt16 each.
]
#src("src/decode/batch.jl","src/codec/common.jl","test/codecs.jl")

#section[Which conversions need shared state?][Format pairs are directional. A value can have different codes. Reversing an embedding can fail.]
#cols[
  #fig("13   /   Ordered pairs · batch conversion of codes")[
    #grid(columns:(1fr,1fr,1fr),gutter:6pt,
      [#boxy[110 identical]
       #down
       #boxy(kind:1)[Keep codes]],
      [#boxy[1,269 embeddings]
       #down
       #boxy(kind:1)[Remap all members]],
      [#boxy[10,285 partial]
       #down
       #boxy(kind:2)[Check selected codes]])
  ]
  #v(8pt)
  #fig("14   /   Lazy publication · one slot per ordered pair")[
    #grid(columns:(1fr,1fr,1fr),gutter:6pt,
      boxy(kind:3)[Building task],boxy(kind:3)[Atomic slot],boxy(kind:3)[Reading task])
    #v(7pt)
    #grid(columns:(1fr,1fr,1fr),gutter:6pt,boxy[Acquire reads empty],boxy[`nothing`],boxy[Idle])
    #v(7pt)
    #flow(boxy[Build privately],boxy(kind:1)[Release → table],boxy(kind:1)[Acquire → use])
    #v(9pt)
    Concurrent builders may publish equivalent completed arrays. Publication protects the mapping. Callers coordinate access to their own buffers.
  ]
][
  #sample("pairs")
  Signed finite (4, 2) code 4 becomes signed extended (8, 4) code 64. On the way back, 1.5 fits but 1.125 fails. The destination retains all its original entries.

  == Spend 512 bytes on demand
  A mapping has 256 UInt16 entries. The sentinel 256 marks an invalid source code or missing target member. Check UInt16 sources before indexing.

  Scalar calls, typed Valum conversions, identity routes and empty or single indexed selections bypass pair construction. A full decoded view can use the pair mapping directly.
]
#src("src/encode/transcode.jl","src/codec/tables.jl","test/transcode.jl")

#section[When to fuse a reduction][Choose the amount of reusable storage from the number of passes and the required summation semantics.]
#cols[
  #fig("15   /   AVX2 sum · 32 three- or four-bit byte codes")[
    #lane(("1–8","9–16","17–24","25–32"))
    #grid(columns:(1fr,)*4,down,down,down,down)
    #lane(("Unpack + A","Unpack + B","Unpack + C","Unpack + D"),kind:1)
    #down
    #lane(("A + B","C + D"))
    #down
    #boxy(kind:3)[Combine eight lanes, reduce to Float32, then add the scalar tail]
  ]
  #v(8pt)
  #fig("16   /   Total ns per input · signed finite (4, 2), n = 2,048")[
    #let bar(t,x,col) = grid(columns:(116pt,1fr,48pt),align:(left+horizon,left+horizon,right+horizon),gutter:6pt,
        text(11pt,t),rect(height:11pt,width:x*200%,fill:col,stroke:none),text(11pt,str(x)))
    #bar("Direct · 1 pass",0.0613,blue)
    #v(8pt)
    #bar("Buffer · 1 pass",0.0672,pine)
    #v(8pt)
    #bar("Direct · 8 passes",0.4845,blue)
    #v(8pt)
    #bar("Buffer · 8 passes",0.1704,pine)
  ]
][
  #sample("sum")
  == Dispatch on the mapped function
  The specialized `sum` method recognizes `typeof(valueof)` and an indexed decoded view. With no keywords, a supported width, AVX2 and at least 32 byte inputs, it accumulates four vectors per block. The indexed fallback reads the table. The encoded code sum returns UInt64.

  == Interpret the crossover
  The buffered trial decodes once into existing storage. In the recorded eight-pass trial it took 35% of the direct time. Measurements are medians of nine warmed trials on an i9-14900K, one thread, Julia 1.14.0-rc1. Measure again on the target CPU.

  #note[*Numerical limit.* Exact decoding still permits different Float32 sums when additions are regrouped. Choose an explicit order if reproducibility requires one.]
]
#src("src/decode/view.jl","src/encode/view.jl","benchmark/codecs-current.csv","benchmark/README.md")

#section[How to review a kernel change][Verify the public result before inspecting the specialization. Keep tests independent of instruction spelling.]
#cols[
  #fig("17   /   Evidence for a proposed optimization")[
    #flow(boxy[Independent grid],boxy[Scalar methods],boxy(kind:1)[All 12,288 codes])
    #v(8pt)
    #flow(boxy[Vector methods],boxy[Native and generic],boxy(kind:1)[Values and errors])
    #v(8pt)
    #flow(boxy[Inferred types],boxy[LLVM and native code],boxy(kind:1)[Measured throughput])
  ]
  #v(8pt)
  #sample("inspect")
  Run the walkthrough with `--inspect`. The wrapper should infer `Vector{Float32}`. On the reviewed Julia 1.14.0-rc1 native build, the wrapper called `_decode_batch!`, then `_register_decode!`. The byte loop used `vpmovzxbd`, `vpermd` and `vpsllvd`. The generic build selected the portable path.
][
  == Change the representation
  Revisit code width, reserved values, bias, table indices and the 256 failure sentinel together. Check canonical NaNs and gradual underflow. Unsigned (8, 1) code 1 represents $2^(-127)$, a Float32 subnormal.

  == Change a loop
  Exercise both carrier widths around 8, 16 and 32 elements. Put an invalid value at the end and verify untouched output. Inspect overlap with the source of an inverse view. Compare scalar tails with the independent grid in `test/codecs.jl`.

  == Change dispatch
  Check method ambiguities, inferred return types and target guards. Separate compilation and cache creation from warmed measurements. Benchmark short vectors as well as long runs.

  #note[The companion README lists the reproducible commands. The walkthrough checks the illustrated cases. The package suite covers the full format matrix.]
]
#src("test/runtests.jl","test/codecs.jl","test/views.jl","test/transcode.jl",".github/workflows/CI.yml")
