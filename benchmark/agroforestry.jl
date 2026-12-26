module AgroforestryBenchmark

using Statistics: median
include("../examples/agroforestry/check.jl")

# Each sample starts with a fresh canopy. The timer includes geometry, the
# scene-wide light solve, leaf physiology and publication of leaf states.
function sample_ms(shade, executor)
    elapsed = @elapsed begin
        plot = stand(; shade)
        sim = run!(plot.model; executor)
    end
    check_plot((; plot, sim))
    return elapsed * 1000
end

function measure(shade, executor, pairs)
    # Exercise the uninstrumented calls before measuring either backend.
    sample_ms(shade, nothing)
    sample_ms(shade, executor)
    cpu = zeros(pairs)
    gpu = similar(cpu)
    GC.gc()
    for i in eachindex(cpu)
        if isodd(i)
            cpu[i] = sample_ms(shade, nothing)
            gpu[i] = sample_ms(shade, executor)
        else
            gpu[i] = sample_ms(shade, executor)
            cpu[i] = sample_ms(shade, nothing)
        end
    end
    return (; shade, cpu_ms=median(cpu), gpu_ms=median(gpu), wins=count(cpu .> gpu), pairs,
            cpu_samples_ms=cpu, gpu_samples_ms=gpu)
end

"""
    AgroforestryBenchmark.compare(driver; pairs=16)

Time both complete noon scenarios after warmup. Import the driver first,
e.g. `import Metal` then `AgroforestryBenchmark.compare(:Metal)`. Both
executors use ArchimedLight on the CPU. Only the leaf executor changes.
"""
function compare(driver; pairs=16)
    pairs >= 2 && iseven(pairs) || throw(ArgumentError("Use a positive even pair count"))
    driver in PlantSimEngine.available_devices() && driver !== :CPU || error("GPU unavailable: $driver")
    executor = PlantSimEngine.GPU(driver; strict=true)
    @show Base.active_project() VERSION Sys.CPU_NAME Threads.nthreads() driver
    for p in (PlantSimEngine, PlantBiophysics, PlantMeteo, ArchimedLight)
        @show pkgdir(p) pkgversion(p)
    end
    # Verify the actual GPU batch counts and numerical parity outside the timer.
    checked = check_stand(; driver)
    @assert all(isempty, checked.differences)
    return (open_sky=measure(false, executor, pairs), shaded=measure(true, executor, pairs))
end

end
