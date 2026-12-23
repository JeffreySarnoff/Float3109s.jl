# Common measurement loop. Report elapsed time per input element.
using Float3109s, Random

# Prevent common subexpression elimination between repeated pure reductions.
Base.@noinline invoke_once(fn::F) where F = Base.inferencebarrier(fn())
function trial(fn::F,reps) where F
    result = nothing
    start = time_ns()
    for _ in 1:reps
        result = invoke_once(fn)
    end
    elapsed = time_ns()-start
    @assert result !== nothing
    elapsed / reps
end

function measure(label,n,jobs)
    rng = MersenneTwister(3109)
    samples = [Float64[] for _ in jobs]
    reps = max(2,cld(262144,n))
    for (_,fn) in jobs
        trial(fn,2)
    end
    for _ in 1:9, i in randperm(rng,length(jobs))
        push!(samples[i],trial(jobs[i][2],reps)/n)
    end
    for ((name,fn),times) in zip(jobs,samples)
        println(join((label,n,name,round(sort!(times)[5],digits=4),allocated(fn)),','))
    end
    flush(stdout)
end
allocated(fn::F) where F = @allocated fn()
