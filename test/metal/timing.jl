module LeafMetalTiming

import KernelAbstractions, Metal
include("scene.jl")

const EXT = Base.get_extension(PlantBiophysics, :PlantBiophysicsMetalExt)

function device_stage(n)
    # Isolate a packed array, leaving the same upload, dispatch, synchronization,
    # download and scatter as in the actual Monteith method.
    lights = (0., 250., 900., 1600.)
    env = Atmosphere(T=25., Wind=1.5, P=101.3, Rh=0.65, duration=Hour(1))
    inputs = map(1:n) do i
        light = lights[mod1(i, 4)]
        EXT._leaf_input(Monteith(maxiter=100), Fvcb(α=0.24), Medlyn(0.03, 12.),
            env, light, 0.45light, 0.8, 0.03, -1.0)
    end
    output = Vector{typeof(EXT.EMPTY_LEAF)}(undef, n)
    indices = collect(1:n)
    constants = EXT._leaf_constants(PlantMeteo.Constants())
    EXT._compute!(output, inputs, indices, constants)
    samples = map(1:9) do i
        start = time_ns()
        for _ in 1:4
            EXT._compute!(output, inputs, indices, constants)
        end
        (time_ns() - start) / 4e6
    end
    @assert all(x -> all(isfinite, values(x)), output)
    return sort(samples)[5]
end

# Compare the same number of warm simulation steps. Keep model preparation
# and first compilation outside the timer. Include transfers and write-back.
function time_steps(sim, steps)
    start = time_ns()
    continue!(sim; steps)
    return (time_ns() - start) / (steps * 1e6)
end

function measure(n; steps=4, repeats=9)
    law = Medlyn(0.03, 12.)
    scene() = leaf_scene(law; n)
    check = run!(scene(); executor=PlantSimEngine.GPU(), performance=true)
    @assert PlantSimEngine.Advanced.runtime_performance(check).counts[:scheduled_gpu_batches] > 0
    cpu = run!(scene())
    gpu = run!(scene(); executor=PlantSimEngine.GPU())
    time_steps(cpu, steps)
    time_steps(gpu, steps)
    cpu_ms, gpu_ms = Float64[], Float64[]
    for i in 1:repeats
        isodd(i) && push!(cpu_ms, time_steps(cpu, steps))
        push!(gpu_ms, time_steps(gpu, steps))
        iseven(i) && push!(cpu_ms, time_steps(cpu, steps))
    end
    for i in 1:n
        @assert isapprox(final_state(cpu, i).A, final_state(gpu, i).A; atol=3e-4, rtol=2e-4)
    end
    middle = cld(repeats, 2)
    return (; n, cpu_ms=sort!(cpu_ms)[middle], gpu_ms=sort!(gpu_ms)[middle],
        packed_ms=device_stage(n))
end

end

LeafMetalTiming.Metal.functional() || error("A functional Metal device is required")
map(LeafMetalTiming.measure, (131, 2048))
