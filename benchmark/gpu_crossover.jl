module LeafCrossover

using Dates, PlantBiophysics, PlantMeteo, PlantSimEngine, Statistics
const PSE = PlantSimEngine
include("../test/gpu/agroforestry.jl")

# The PlantSimEngine extension synchronizes the backend before copying results
# back to the host. This timer includes gathering, transfers and publication.
function step_ms!(sim)
    dt = @elapsed continue!(sim; steps=length(PAR))
    return 1000 * dt / length(PAR)
end

function check_cycle!(cpu, gpu, n)
    max_A = max_H = closure = 0.0
    for t in eachindex(PAR)
        continue!(cpu)
        continue!(gpu)
        for i in 1:n
            ref = final_state(cpu, i)
            got = final_state(gpu, i)
            check_leaf(NamedTuple{OUTPUTS}(ref), NamedTuple{OUTPUTS}(got), i, t)
            for s in (ref, got)
                @assert isapprox(s.Ra_SW_f, (0.8 + 0.2 * 1.1) * PAR[t]; rtol=3eps(Float32))
                @assert isapprox(s.aPPFD, 0.8 * PAR[t] * PlantMeteo.Constants().J_to_umol;
                    rtol=3eps(Float32))
            end
            max_A = max(max_A, abs(ref.A - got.A))
            max_H = max(max_H, abs(ref.H - got.H))
            closure = max(closure, abs(got.Rn - got.H - got.λE))
        end
    end
    @assert closure <= 1e-4
    return (; max_A, max_H, closure)
end

function compare(n, executor; pairs=16)
    pairs >= 2 && iseven(pairs) || throw(ArgumentError("Use a positive even pair count"))
    # Instrument a separate cycle. Never include counters in either timer.
    audit = run!(scene(n, 1); steps=length(PAR), executor, performance=true)
    batches = get(PSE.Advanced.runtime_performance(audit).counts, :scheduled_gpu_batches, 0)
    @assert batches == 3 * length(PAR) # absorption, two crops together, shade
    warm = 2
    cpu = run!(scene(n, warm + pairs + 1); steps=0)
    gpu = run!(scene(n, warm + pairs + 1); steps=0, executor)
    for _ in 1:warm
        step_ms!(cpu)
        step_ms!(gpu)
    end
    tc = zeros(pairs)
    tg = similar(tc)
    GC.gc()
    for i in 1:pairs
        if isodd(i)
            tc[i] = step_ms!(cpu)
            tg[i] = step_ms!(gpu)
        else
            tg[i] = step_ms!(gpu)
            tc[i] = step_ms!(cpu)
        end
    end
    errors = check_cycle!(cpu, gpu, n)
    println("cpu_samples_ms,", n, ",", join(tc, ","))
    println("gpu_samples_ms,", n, ",", join(tg, ","))
    return (; leaves=n, cpu_ms=median(tc), gpu_ms=median(tg), speedup=median(tc)/median(tg),
        wins=count(tc .> tg), pairs, batches, checked=length(OUTPUTS)*n*length(PAR), errors...)
end

"""
    LeafCrossover.sweep(driver; sizes, pairs=16)

Import the driver before calling, e.g. `import CUDA` then `LeafCrossover.sweep(:CUDA)`.
Measure warm computation with prescribed light and a four-hour weather cycle.
The first sustained win needs at least two measured sizes and 75% of paired
cycles faster on the GPU at that size and every larger size in this sweep.
"""
function sweep(driver; sizes=(12, 48, 96, 192, 384, 768, 1536, 3072, 6144, 12288, 24576), pairs=16)
    driver in PSE.available_devices() && driver !== :CPU || error("GPU unavailable: $driver")
    issorted(sizes) && allunique(sizes) && !isempty(sizes) ||
        throw(ArgumentError("Pass increasing leaf counts"))
    executor = PSE.GPU(driver; strict=true)
    @show Base.active_project() VERSION Sys.CPU_NAME Threads.nthreads() driver
    for p in (PSE, PlantBiophysics, PlantMeteo)
        @show pkgdir(p) pkgversion(p)
    end
    results = map(sizes) do n
        GC.gc()
        println("Measuring ", n, " leaves")
        flush(stdout)
        result = compare(n, executor; pairs)
        println("result,", join(values(result), ","))
        flush(stdout)
        result
    end
    println("summary,", join(keys(first(results)), ","))
    for row in results
        println("summary,", join(values(row), ","))
    end
    win(r) = r.speedup > 1 && 4 * r.wins >= 3 * r.pairs
    i = findlast(!win, results)
    firstwin = isnothing(i) ? 1 : i + 1
    sustained = firstwin < length(results) ? results[firstwin].leaves : missing
    println("First sustained GPU win in tested sizes: ", sustained)
    return results
end

end
