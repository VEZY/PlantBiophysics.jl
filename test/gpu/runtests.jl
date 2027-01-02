module LeafGPUTests

using Test
include("scene.jl")
include("repeated.jl")
const PSE = PlantSimEngine

# Use a fresh session with the selected driver installed. Its import alone
# must activate both the engine backend and the leaf kernel.
const driver = Symbol(get(ENV, "PLANTBIOPHYSICS_GPU", ""))
if driver === :Metal
    import Metal
    const ExpectedBackend = Metal.MetalBackend
elseif driver === :CUDA
    import CUDA
    const ExpectedBackend = CUDA.CUDABackend
elseif driver === :AMDGPU
    import AMDGPU
    const ExpectedBackend = AMDGPU.ROCBackend
elseif driver === :oneAPI
    import oneAPI
    const ExpectedBackend = oneAPI.oneAPIBackend
else
    error("Set PLANTBIOPHYSICS_GPU to Metal, CUDA, AMDGPU or oneAPI")
end

gpu_batches(sim) = get(PSE.Advanced.runtime_performance(sim).counts, :scheduled_gpu_batches, 0)

function check_device(ext, sim, application)
    batch = only(b for b in sim.execution_plan.batches if b.application.id === application)
    inputs = only(batch.context_state.workspace.buffers).buffers.inputs
    @test ext.KernelAbstractions.get_backend(inputs) isa ExpectedBackend
end

function check_leaf_outputs(cpu, gpu, ids)
    for i in ids, name in keys(PSE.outputs_(Monteith()))
        ref = getproperty(final_state(cpu, i), name)
        value = getproperty(final_state(gpu, i), name)
        atol = name === :H ? 1e-3 : 3e-4
        @test name === :iter ? value == ref : isapprox(value, ref; atol, rtol=2e-4)
    end
end

@testset "Leaf energy balance on $driver" begin
    @test driver in PSE.available_devices()
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    @test !isnothing(ext)
    medlyn = Medlyn(0.03, 12.)
    for photo in (Fvcb(α=0.24), ConstantAGs(10.)),
        law in (medlyn, ConstantGs(0., 0.15), Tuzet(0.03, 12., -1.5, 2., 30.))
        executor = law === medlyn ? PSE.GPU(strict=true) : PSE.GPU(driver; strict=true)
        cpu = run!(leaf_scene(law; n=4, photo))
        gpu = run!(leaf_scene(law; n=4, photo); executor, performance=true)
        @test gpu_batches(gpu) == 1
        check_device(ext, gpu, :tree__energy_balance)
        check_leaf_outputs(cpu, gpu, 1:4)
    end

    @testset "Two photosynthesis models with the same stomatal law" begin
        function mixed_scene()
            overrides = (Override(object=7, application=:photosynthesis, model=ConstantAGs(12.5)),)
            return canopy(
                leaf_tree(:light_response, 1:4, medlyn; photo=Fvcb(α=0.24)),
                leaf_tree(:forced, 5:8, medlyn; photo=ConstantAGs(10.), overrides),
            )
        end
        cpu = run!(mixed_scene())
        gpu = run!(mixed_scene(); executor=PSE.GPU(driver; strict=true), performance=true)
        @test gpu_batches(gpu) == 2
        check_device(ext, gpu, :light_response__energy_balance)
        check_device(ext, gpu, :forced__energy_balance)
        check_leaf_outputs(cpu, gpu, 1:8)
        @test final_state(gpu, 1).A != final_state(gpu, 4).A
        @test final_state(gpu, 5).A == final_state(gpu, 8).A == 10.
        @test final_state(gpu, 7).A == 12.5
    end

    check_repeated_steps(PSE.GPU(driver; strict=true))

    unsupported() = leaf_scene(Medlyn(Float16(0.03), Float16(12)); n=4)
    fallback = run!(unsupported(); executor=PSE.GPU(driver), performance=true)
    @test gpu_batches(fallback) == 0
    @test final_state(fallback, 3).A == final_state(run!(unsupported()), 3).A
    @test_throws ArgumentError run!(unsupported(); executor=PSE.GPU(driver; strict=true))
end

include("light.jl")
include("iterative.jl")
include("physiology.jl")
include("gas_exchange.jl")
include("surface.jl")
include("steady.jl")
include("dynamic.jl")
include("c4.jl")

end
