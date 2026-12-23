module LeafGPUTests

using Test
include("scene.jl")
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

@testset "Leaf energy balance on $driver" begin
    @test driver in PSE.available_devices()
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    @test !isnothing(ext)
    medlyn = Medlyn(0.03, 12.)
    for law in (medlyn, ConstantGs(0., 0.15), Tuzet(0.03, 12., -1.5, 2., 30.))
        executor = law === medlyn ? PSE.GPU(strict=true) : PSE.GPU(driver; strict=true)
        cpu = run!(leaf_scene(law; n=4))
        gpu = run!(leaf_scene(law; n=4); executor, performance=true)
        @test gpu_batches(gpu) == 1
        batch = only(b for b in gpu.execution_plan.batches if b.application.id === :tree__energy_balance)
        inputs = only(batch.context_state.workspace.buffers).buffers.inputs
        @test ext.KernelAbstractions.get_backend(inputs) isa ExpectedBackend
        for i in 1:4, name in keys(PSE.outputs_(Monteith()))
            ref = getproperty(final_state(cpu, i), name)
            value = getproperty(final_state(gpu, i), name)
            atol = name === :H ? 1e-3 : 3e-4
            @test name === :iter ? value == ref : isapprox(value, ref; atol, rtol=2e-4)
        end
    end

    unsupported() = leaf_scene(medlyn; n=4, photo=FvcbIter())
    fallback = run!(unsupported(); executor=PSE.GPU(driver), performance=true)
    @test gpu_batches(fallback) == 0
    @test final_state(fallback, 3).A == final_state(run!(unsupported()), 3).A
    @test_throws ArgumentError run!(unsupported(); executor=PSE.GPU(driver; strict=true))
end

end
