#import "style.typ": *
#show: doc

#v(10pt)
#label[ENGINEERING REFERENCE   /   01]
#v(16pt)
#text(39pt,weight:"bold")[Float3109s.jl]
#v(5pt)
#text(23pt,fill:teal)[Design of a small binary format library]
#v(14pt)
#text(14pt,fill:dim)[One format gives each code a fixed numerical meaning. The library keeps both representations available so that callers can choose compact storage, numerical access or an explicit change of precision.]
#v(15pt)
#block(width:100%,fill:ink,inset:15pt,radius:4pt)[
  #set text(fill:white)
  #text(9pt,fill:rgb("#96dcd3"),tracking:0.7pt)[SIGNED FINITE   /   WIDTH 4   /   PRECISION 2]
  #v(9pt)
  #grid(columns:(1fr,1fr,1fr),align:center+horizon,
    [#text(17pt,weight:"bold")[`Datum{F}`] \ #v(3pt) `0x04`  ·  1 byte],
    [`decode`  → \ ←  `encode`],
    [#text(17pt,weight:"bold")[`Valum{F}`] \ #v(3pt) `1.0f0`  ·  4 bytes])
]
#v(7pt)
== Reading guide
#table(columns:(0.8fr,3.4fr,5fr),
  [Page],[Design question],[What to look for],
  [02],[#link((page: 2, x: 0pt, y: 0pt))[Where does each decision live?]],[Module responsibilities and dependencies],
  [03],[#link((page: 3, x: 0pt, y: 0pt))[What does a value guarantee?]],[Types, canonical forms and equality],
  [04],[#link((page: 4, x: 0pt, y: 0pt))[How does a code acquire meaning?]],[Binary grids and exact membership],
  [05],[#link((page: 5, x: 0pt, y: 0pt))[When may the number change?]],[Rounding, saturation and double rounding],
  [06],[#link((page: 6, x: 0pt, y: 0pt))[Who owns the data?]],[Vector writes, failure behavior and views],
  [07],[#link((page: 7, x: 0pt, y: 0pt))[How do formats interact?]],[Conversion routes and concurrent publication],
  [08],[#link((page: 8, x: 0pt, y: 0pt))[How do fast paths stay equivalent?]],[CPU selection, packed lanes and reductions],
  [09],[#link((page: 9, x: 0pt, y: 0pt))[What does the design cost?]],[Storage budget and measured trade-offs],
  [10],[#link((page: 10, x: 0pt, y: 0pt))[How can a change be checked?]],[Evidence, limitations and regression tests],
)
#v(1fr)
#text(10pt,fill:dim)[*Scope.* This document describes the implementation at revision #raw(revision.slice(0,7)). Numerical terminology follows the local IEEE P3109/D1 draft, especially §§4.2 and 4.7. The draft is unapproved. This document makes no conformance claim.]

#start("02","Architecture",[Where each decision lives],[The central design choice is to check external data when it enters a format. Subsequent operations can use the format carried by the value’s type.])

== Three operations with different guarantees
#table(columns:(1.2fr,2fr,2.3fr),
  [Operation],[Caller chooses],[Guarantee],
  [Representation change],[`encode(v)` or `decode(d)`],[Same format, same member],
  [Exact format change],[`transcode(g, x)`],[Same number and representation kind, or failure],
  [Projection],[`g(x, rounding, saturation)`],[A member of the chosen format under both policies],
)
For example, converting 1.0 from four to eight bits may change the code. In signed finite (4, 2), rounding 1.125 to nearest gives 1.0. Keeping these decisions separate prevents an exact conversion from silently choosing a rounding policy.

== Responsibilities and dependency order
#table(columns:(1.5fr,3.9fr),
  [Source area],[Responsibility],
  [`src/types`],[Validate descriptors and define payloads, metadata queries, comparison and display.],
  [`src/codec`],[Provide shared bit operations, buffer checks, forward tables, format relationships and vector behavior.],
  [`src/decode`],[Map codes to exact values and implement indexed sums.],
  [`src/encode`],[Compute candidate codes, validate membership, encode batches, sum codes and map between formats.],
  [`src/projection`],[Round a magnitude and select the destination code under the saturation policy.],
)
The entry point includes the files in dependency order within a single Julia module. The table builder starts from integer fields and Float64 arithmetic. This keeps the dependency one-way. Checked constructors can rely on the completed tables without participating in their construction.

== Where to extend the library
For a new vector kernel, keep validation and format dispatch at the existing entry point. Specialize only the loop that consumes valid inputs. For a new numerical policy, extend projection and leave exact membership unchanged.

#note[Deliberate limits.][The library supplies deterministic projection and host reductions. General target-format arithmetic, stochastic rounding and a packed bitstream format lie outside this interface.]
#sources("src/Float3109s.jl","src/codec/tables.jl","src/types/values.jl")

#start("03","Representation",[What a value guarantees],[The format is a zero-field object. Its concrete type carries width, precision, signedness and domain, so a vector pays for one payload per element.])

== Descriptors and eligible formats
`Binary(K, P, s, d)` normalizes the integers to `Int16`. Choose `SIGNED` or `UNSIGNED` and `FINITE` or `EXTENDED`. Precision includes the implicit leading bit. `BinaryFormat` is the abstract descriptor. `Binary` validates the parameters when constructing an instance.

#table(columns:(1.4fr,1.1fr,1.6fr,1.6fr),
  [Layer],[Width],[Signed precision],[Unsigned precision],
  [Description],[$K > 2$],[$1 <= P < K$],[$1 <= P <= K$],
  [Byte codecs],[$3 <= K <= 8$],[$1 <= P < K$],[$1 <= P < K$],
)
There are 27 eligible width–precision pairs. Each admits four choices of tags, yielding 108 formats. Wider descriptors and unsigned full-width precision remain useful for metadata. Codec entry points reject them before accessing a table.

== Two representations of one member
#example("membership")
Here `F = typeof(f)`. A `Datum{F}` holds a validated UInt8. A `Valum{F}` is an `AbstractFloat` with a canonical Float32 field. The union `BinaryValue{F}` supports shared dispatch. Use concrete element types for contiguous storage. `formatof` returns the instance for either representation or its type.

== Equality follows the question
#table(columns:(1.8fr,3.7fr),
  [Question],[Rule],
  [Same format?],[`sameformat` compares the concrete format, including both tags.],
  [Same member?],[`samedatum` accepts either representation and recognizes canonical NaN within one format.],
  [Same stored code?],[Datum equality and hashing include both format and code.],
  [Same number?],[Valums compare and hash through Float32. NaN fails `==` and matches under `isequal`. Both input zero signs become positive zero.],
)
#sources("src/types/Binary.jl","src/types/Datum.jl","src/types/Valum.jl")

#start("04","Numerical model",[From bits to an exact value],[The mathematical grid defines membership. Scalar formulas, reverse tables and vector shuffles all implement that same relation.])

== Decode the integer fields
Let $s$ be 1 for signed formats and 0 otherwise. Define $H=2^(K-s)$, $q=2^(P-1)$ and $B=2^(K-P-s)$. For a valid code $c$, take $m=c mod H$ and divide $m$ by $q$ to obtain quotient $E$ and remainder $T$. Resolve reserved codes first.

#table(columns:(1.45fr,1fr,1.65fr,1.45fr),
  [Format],[NaN],[Positive infinity],[Negative infinity],
  [Signed finite],[$H$],[Absent],[Absent],
  [Signed extended],[$H$],[$H-1$],[$2H-1$],
  [Unsigned finite],[$H-1$],[Absent],[Absent],
  [Unsigned extended],[$H-1$],[$H-2$],[Absent],
)
For all other codes, take $A=T$ when $E=0$ and $A=q+T$ otherwise. The finite magnitude is
$ abs(x) = A dot 2^(max(E,1)-B+1-P). $
Negate the magnitude for signed codes above $H$. Code zero is always positive zero. The builder scales in Float64 before storing the exact Float32 result. Keep gradual underflow enabled for code 1 in unsigned (8, 1), which is $2^(-127)$.

== Worked grid · signed finite (4, 2)
#table(columns:(1.35fr,1fr,1fr,1fr,1fr,1fr,1fr,1fr,1fr),
  [Low bits],[000],[001],[010],[011],[100],[101],[110],[111],
  [Sign 0],[0],[0.25],[0.5],[0.75],[1],[1.5],[2],[3],
  [Sign 1],[NaN],[−0.25],[−0.5],[−0.75],[−1],[−1.5],[−2],[−3],
)
Code `0x04` gives $m=4$, $E=2$, $T=0$, $B=2$ and $A=2$. Its magnitude is $2 dot 2^(-1)=1$. Switching the domain to extended replaces the two endpoints ±3 with infinities.

== Why reverse lookup still needs validation
Signed scalar encoding indexes by the sign, exponent and leading fraction bits. Unsigned encoding derives a code arithmetically. Either can propose a code for a nonmember. Raw inputs must match the decoded candidate, allowing canonical NaN and zero. Float64 inputs must first survive an exact Float32 round trip, apart from NaN.

#note[Counterexample.][For `Binary(4, 2, SIGNED, FINITE)`, 1.125 and 1.0 share the same sign, exponent and leading fraction bit. Both select code 4 in the reverse table. Only 1.0 equals its decoded value. This is why a trusted Valum can skip the comparison.]
#sources("src/codec/tables.jl","src/decode/scalar.jl","src/encode/scalar.jl")

#start("05","Numerical policy",[When the number may change],[A one-argument call `f(x)` requires exact membership. To accept an inexact Float32 or Float64, supply both policies to `project(f, x, rm, sat)` or equivalently `f(x, rm, sat)`. Both return a Valum.])

== Round on the unbounded grid
For a nonzero finite magnitude $a$, choose $e=max(floor(log_2 a),1-B)$ and scale to $z=a dot 2^(P-1-e)$ in Float64. The lower magnitude index is $m=(e+B-1)q+floor(z)$. The fractional remainder $r=z-floor(z)$ determines whether to advance by one. An increment carries naturally into the next exponent. Index parity also handles $P=1$.

#table(columns:(2fr,3.4fr),
  [Rounding mode],[Advance the magnitude index when…],
  [`RoundNearest`],[$r>1/2$, or $r=1/2$ and $m$ is odd.],
  [`RoundNearestTiesAway`],[$r>=1/2$.],
  [`RoundToZero`],[Never.],
  [`RoundUp`  /  `RoundDown`],[Inexact and positive / inexact and negative, respectively.],
  [`RoundToOdd`],[Inexact and $m$ is even. Exact inputs retain their index.],
)
== Resolve the range
NaN maps to the format’s NaN. Either input zero or a rounded zero gives positive zero. Infinities skip rounding. A remaining negative result in an unsigned format lies below the lower bound. For out-of-range results, the exceptional value is infinity of the requested sign if available, otherwise NaN.

#table(columns:(1.4fr,4fr),
  [Saturation mode],[Action outside the finite interval],
  [`SatFinite`],[Clamp to the nearest finite endpoint, including for infinite input.],
  [`SatPropagate`],[Preserve a representable input infinity. Clamp all other cases.],
  [`SatNone`],[Clamp finite inputs rounded toward zero, including directed rounding toward the interior. Otherwise return the exceptional value.],
)
#example("rounding")
#note[Keep the input precision.][For `Binary(4, 2, SIGNED, FINITE)`, $1.25+2^(-30)$ rounds to 1.5 under nearest-even. Converting to Float32 first erases the increment and produces a tie that rounds to 1.0.]

#sources("src/projection/project.jl","src/projection/modes.jl")

#start("06","Storage and ownership",[Who owns the data?],[Choose the result’s lifetime first. A full view exposes the fixed mapping. An indexed view reads a selection on demand. A destination vector holds an independent result.])

== Fixed mapping, mutable selection
#example("selection")
The code is zero-based and Julia’s table index is one-based. Both occurrences of code 4 select the same precomputed value. Editing the first index changes what `live[1]` selects. The table entry and the collected snapshot remain unchanged.

The views are read-only. A raw source can change after construction, so subsequent access must still enforce validity. Trusted typed inputs permit shortcuts such as cancelling inverse operations. Keep the source stable throughout a traversal.

== Materialize into caller storage
#table(columns:(2.65fr,3fr),
  [Interface],[Data flow],
  [`decode!(vs, ds)`],[Typed data or raw UInt8/UInt16 codes to a Valum vector whose type specifies the format.],
  [`encode!(ds, vs)`],[Valums or raw Float32 values to a Datum vector.],
  [`decode!(xs, f, codes)`],[UInt8 or UInt16 codes to Float32.],
  [`encode!(codes, f, xs)`],[Float32 to UInt8 or UInt16 codes.],
)
Use concrete, equal-length vectors with disjoint storage, including the underlying source of a view. A successful call returns the destination and writes the entire result. Comparing an existing element would add a read and a decision to each store.

== Failure before mutation
Length mismatch raises `DimensionMismatch`. Detected overlap raises `ArgumentError`. Invalid raw members raise `DomainError` before output is written. For codes, a bitwise OR can expose excess high bits across a block. Every UInt8 is legal at width eight. The code check reports the width on failure. Checked Float32 encoding can instead rescan for the first invalid value.

#note[Caller responsibility.][Use initialized sources created through supported constructors. Forged typed payloads and concurrent mutations invalidate the assumptions behind unchecked loads.]
#sources("src/codec/common.jl","src/decode/view.jl","src/encode/view.jl")

#start("07","Exact format changes",[How formats interact],[`transcode` preserves the numerical member and the representation kind. A missing destination member is an error. Use projection when a numerical approximation is acceptable.])

#example("conversion")
== Classify once for each ordered pair
The builder compares forward tables using canonical Float32 bit patterns. This treats canonical NaNs consistently and distinguishes agreement on code positions from agreement on the set of values.

#table(columns:(1.35fr,0.85fr,3.7fr),
  [Relation],[Pairs],[Consequence for a batch of codes],
  [Code identity],[110],[Reuse the source codes after any required input validation.],
  [Exact embedding],[1,269],[All source values exist in the target. Remap their codes.],
  [Partial],[10,285],[Check the selected values for missing members before writing.],
)
The 108 self-pairs have code identity. Signed extended (3, 1) and (3, 2) also have identical ordered grids in both directions. Their format types remain distinct. Reversing an embedding can produce a partial conversion.

== Pay for mappings on demand
Scalar conversion needs no pair cache. For a reusable nonidentity code mapping, the implementation builds a 256-entry UInt16 table. It reserves 256 for failure, leaving all 256 possible UInt8 results available. Raw byte checks can combine source validity and destination membership. Wider codes must pass a range check before indexing.

`transcode!(dst, src)` takes the target from the typed destination. `transcode!(out, g, f, codes)` names the target first, then the source. A Valum already carries the numerical payload, so preserving that payload only requires establishing membership in the target.

== Publish complete tables
Each ordered pair has a slot. A reader uses an acquire load. A builder fills a private table and publishes it with a release store. Concurrent first users can build equivalent copies. Readers only observe complete mappings. Published tables have no eviction policy.

#note[Concurrency boundary.][Publication protects shared lookup state. Callers remain responsible for coordinating writes to their own buffers.]
#sources("src/codec/tables.jl","src/encode/transcode.jl","test/transcode.jl")

#start("08","Vector kernels",[Keeping fast paths equivalent],[Specialization depends on the format, the source element type and the CPU target. All paths share the same canonical grid and must handle the final incomplete block.])

== Select the implementation
Julia versions exposing `Base.@cpu_supports` can select x86-64 AVX2 kernels. A static availability check keeps older Julia versions such as 1.13 on the portable path. A generic target must be able to run without AVX2.

#table(columns:(1.5fr,4fr),
  [Direction],[Implementation choices],
  [Decode],[Three bits fit one eight-lane register. Four bits use packed entries. Selected five-bit cases use two registers. Wider grids use ordinary lookup or arithmetic.],
  [Encode],[Trusted values can use a byte shuffle on selected small grids. Checked Float32 input needs proof of membership. Validation tables associate a candidate with bits that verify it. A compact hash handles three-bit formats.],
)
== Unpack eight four-bit codes
All canonical Float32 patterns here have zero low halves. Store the upper halves of entries $i$ and $i+8$ together. For signed finite (4, 2), index 4 holds the pair +1 and −1. The packed word is `0x3f80bf80`.

#table(columns:(1fr,1.15fr,1.25fr,1.65fr,0.9fr),
  [Code],[Low 3 bits],[Left shift],[After masking],[Result],
  [`0x04`],[4],[0],[`0x3f800000`],[+1],
  [`0x0c`],[4],[16],[`0xbf800000`],[−1],
)
SIMD.jl widens the block once to `Vec{8,UInt32}`. The AVX2 permutation uses the low three bits. Doubling the masked fourth bit gives each lane’s shift. Mask with `0xffff0000` and reinterpret as Float32. Only the table entries are packed. Each input code still occupies a byte or a UInt16.

== Fuse the consumer when possible
`sum(valueof, decodedview(ds))` can unpack three- or four-bit byte codes directly into four independent eight-lane Float32 accumulators per 32 inputs. A scalar loop covers the tail. `sum(codeof, encodedview(vs))` computes a UInt64 code total without materializing a code vector.

#note[Reduction order matters.][Decoding is exact. A Float32 sum rounds during accumulation. Different groupings can change its low bits, overflow behavior or cancellation.]
#sources("src/decode/batch.jl","src/decode/view.jl","src/encode/shuffle.jl")

#start("09","Resource budget",[What the design costs],[The library shares precomputed tables across calls. Additional memory depends on which format pairs a workload actually converts.])

== Fixed array payloads
#table(columns:(2.6fr,1fr,1.25fr,2fr),align:(left,right,right,left),
  [Data],[Tables],[Bytes],[Purpose],
  [Forward],[108],[49,152],[Exact Float32 values],
  [Reverse],[27],[125,952],[Candidate codes],
  [Validation],[108],[1,513,472],[Checked encoding],
  [Packed forward],[24],[1,152],[Register decoding],
  [Hashed validation],[6],[192],[Three-bit checks],
  [Shuffle],[18],[336],[Byte permutations],
  [Relations],[1],[11,664],[Ordered pair routing],
  [*Total*],[],[*1,701,920*],[],
)
Validation accounts for 89% of this budget. Caching all 11,554 nonidentity pairs would add 5,915,648 bytes at 512 bytes each. These counts exclude array headers, container references, cache slots, temporary copies, executable code and caller storage.

== One pass or repeated use?
For 2,048 typed inputs in signed finite (4, 2), summing directly from codes wins for one pass. For eight passes, decoding once into a reusable buffer takes about 35% of the direct time. Each bar represents the total time per input for the stated work.

#let bar(name,t,color) = grid(columns:(145pt,1fr,66pt),align:(left+horizon,left+horizon,right+horizon),gutter:7pt,
  text(10.4pt,name),rect(width: (t / 0.5)*100%,height:10pt,fill:color,stroke:none),text(10pt)[#t ns])
#bar([One sum · direct],0.0613,ink)
#bar([One sum · buffer],0.0672,teal)
#bar([Eight sums · direct],0.4845,ink)
#bar([Eight sums · buffer],0.1704,teal)

For the same format and length, typed encode and decode took 0.0805 and 0.0509 ns per input. Checked Float32 to UInt8 took 0.2082 ns. Checked UInt8 to Float32 took 0.0566 ns.

#note[Measurement scope.][Repository benchmark medians of nine warmed trials on a Core i9-14900K, AVX2, one thread pinned to CPU 2, Julia 1.14.0-rc1 and LLVM 23.1.4. All 4,860 codec rows reported zero warmed allocations. These are throughput measurements for one machine.]
#sources("benchmark/README.md","benchmark/codecs-current.csv")

#start("10","Verification",[How to check a change],[Start with the invariant affected by the change. Compare the optimized result with an independent expectation before interpreting a timing difference.])

== Evidence by responsibility
#table(columns:(1.7fr,3.8fr),
  [Tests under `test/`],[What to verify],
  [`runtests.jl` \ `values.jl`],[Descriptor bounds, type inference, comparison semantics, method ambiguities and CPU dispatch.],
  [`codecs.jl`],[Enumerate 12,288 codes against the numerical grid. Check canonical special values, lane selection and tails.],
  [`projection.jl`],[Check midpoints and their neighbors, directed rounding, exceptional inputs and double rounding.],
  [`encoding.jl` \ `views.jl`],[Compare checked and trusted paths, handle invalid inputs, exercise alias checks, live selections, snapshots and sums.],
  [`transcode.jl`],[Exercise all 11,664 ordered pairs, invalid mappings, typed destinations, register boundaries and cache behavior.],
)

== Make a late failure observable
#example("failure")
An invalid last code detects implementations that write the valid prefix too early. Repeat this pattern across block boundaries whenever changing a validation loop.

== Review the consequences
- *Change the grid.* Recheck the reserved codes, bias, canonical bit patterns, projection endpoints and all pair classifications. Wider codes also affect the UInt8 payload, the 256 sentinel and the size of every direct mapping.
- *Change a kernel.* Compare native and generic targets, including empty vectors, full blocks and tails. Test both raw carriers and measure short and long batches separately.
- *Change storage.* Recount table bytes and measure first use separately from warmed calls. Check the lifetime of buffers held by views and by pointer-based kernels.

#note[Reproducibility.][Run `examples.jl` in document order. It also checks round trips, table counts and packing assumptions. The companion README gives commands for the full suite, benchmarks and PDF build.]
#sources("test/runtests.jl","test/codecs.jl","test/projection.jl","test/views.jl")
