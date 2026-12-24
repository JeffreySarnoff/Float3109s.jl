# Run from the root with julia --project=. -O3 -t1 benchmark/projection.jl
using Float3109s

@inline apply(p, f, x, i) = p(f, x)
@inline separate(p, f, x, i) = f(x, roundof(p), satof(p))
@inline indexed(p, f, x, i) = f(x, p[i])

function project_loop!(op::F, out, f, xs, p) where F
    @inbounds for i in eachindex(xs, out)
        out[i] = op(p, f, xs[i], i)
    end
    out
end

function measure(op::F, f, xs, p) where F
    out = fill(f(0.0), length(xs))
    project_loop!(op, out, f, xs, p)
    bytes = @allocated project_loop!(op, out, f, xs, p)
    times = map(1:9) do _
        elapsed = @elapsed begin
            for _ in 1:32
                project_loop!(op, out, f, xs, p)
            end
        end
        elapsed * 1e9 / (32 * length(xs))
    end
    println(typeof(roundof(p)), " | ", nameof(op), " | ", sort!(times)[5], " | ", bytes)
    out
end

let f = Binary(4, 2, SIGNED, FINITE), xs = collect(range(-3.25, 3.25, length=16384))
    println((VERSION, Base.libllvm_version, Sys.CPU_NAME, Threads.nthreads()))
    println("mode | method | median_ns_per_input | bytes_per_call")
    for r in (RoundNearest, RoundNearestTiesAway, RoundUp, RoundDown, RoundToZero,
              RoundToOdd, StochasticA(16, 0x7fff), StochasticB(16, 0x7fff),
              StochasticC(16, 0x7fff))
        p = Projection(r, SatFinite)
        a = measure(apply, f, xs, p)
        b = measure(separate, f, xs, p)
        @assert a == b
    end
    samples = UInt16[(i*40503) % UInt16 for i in eachindex(xs)]
    p = Projection(StochasticB(16, samples), SatFinite)
    result = measure(indexed, f, xs, p)
    @assert all(i -> result[i] === p[i](f, xs[i]), eachindex(xs))
end
