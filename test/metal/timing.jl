module LeafMetalTiming

import KernelAbstractions, Metal
include("../gpu/scene.jl")

const ENGINE = Base.get_extension(PlantSimEngine, :PlantSimEngineKernelAbstractionsExt)
const EXT = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)

function device_stage(sim)
    batch = only(b for b in sim.execution_plan.batches if b.application.id === :tree__energy_balance)
    buffers = only(batch.context_state.workspace.buffers).buffers
    constants = EXT._leaf_constants(PlantMeteo.Constants())
    ENGINE._compute!(buffers, true, constants, EXT.EMPTY_LEAF)
    samples = map(1:9) do i
        start = time_ns()
        for _ in 1:4
            ENGINE._compute!(buffers, true, constants, EXT.EMPTY_LEAF)
        end
        (time_ns() - start) / 4e6
    end
    @assert all(x -> all(isfinite, values(x)), buffers.results)
    return sort(samples)[5]
end

# Compare the same number of warm simulation steps. Keep model preparation
# and first compilation outside the timer. Include transfers and write-back.
function time_steps(sim, steps)
    start = time_ns()
    continue!(sim; steps)
    return (time_ns() - start) / (steps * 1e6)
end

function measure(n; steps=4, repeats=9, photo=Fvcb(α=0.24), law=Medlyn(0.03, 12.))
    isodd(repeats) && repeats > 0 || throw(ArgumentError("Use a positive odd repeat count"))
    steps > 0 || throw(ArgumentError("Use a positive step count"))
    scene() = leaf_scene(law; n, photo)
    executor = PlantSimEngine.GPU(strict=true)
    check = run!(scene(); executor, performance=true)
    @assert PlantSimEngine.Advanced.runtime_performance(check).counts[:scheduled_gpu_batches] > 0
    cpu = run!(scene())
    gpu = run!(scene(); executor)
    time_steps(cpu, steps)
    time_steps(gpu, steps)
    cpu_ms, gpu_ms = Float64[], Float64[]
    for i in 1:repeats
        isodd(i) && push!(cpu_ms, time_steps(cpu, steps))
        push!(gpu_ms, time_steps(gpu, steps))
        iseven(i) && push!(cpu_ms, time_steps(cpu, steps))
    end
    for i in 1:n, k in EXT.LEAF_OUTPUTS
        expected, actual = getproperty(final_state(cpu, i), k), getproperty(final_state(gpu, i), k)
        if k === :iter
            @assert actual == expected && actual < 100
        else
            @assert isapprox(actual, expected; atol=k === :H ? 1e-3 : 3e-4, rtol=2e-4)
        end
    end
    middle = cld(repeats, 2)
    return (; n, cpu_ms=sort!(cpu_ms)[middle], gpu_ms=sort!(gpu_ms)[middle],
        packed_ms=device_stage(gpu))
end

end

LeafMetalTiming.Metal.functional() || error("A functional Metal device is required")
map(LeafMetalTiming.measure, (131, 2048))
