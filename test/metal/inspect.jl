module InspectLeafKernel

include("../gpu/scene.jl")
import Metal, KernelAbstractions
const ENGINE = Base.get_extension(PlantSimEngine, :PlantSimEngineKernelAbstractionsExt)
const EXT = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)

# Capture the Apple intermediate representation for one batch launch.
# The return value also keeps the complete listing for manual inspection.
function inspect(law; photo=Fvcb(α=0.24))
    sim = run!(leaf_scene(law; n=4, photo); executor=PlantSimEngine.GPU(strict=true))
    batch = only(b for b in sim.execution_plan.batches if b.application.id === :tree__energy_balance)
    buffers = only(batch.context_state.workspace.buffers).buffers
    constants = EXT._leaf_constants(PlantMeteo.Constants())
    names = Val(EXT.LEAF_OUTPUTS)
    io = IOBuffer()
    Metal.@device_code_air io=io ENGINE._compute!(buffers, true, constants, EXT.EMPTY_LEAF)
    air = String(take!(io))
    kernels = filter(s -> startswith(s, "!air.kernel ="), split(air, '\n'))
    @assert length(kernels) == 1 && occursin(r"^!air.kernel = !\{!\d+\}$", only(kernels))
    @assert !occursin("gpu_gc_pool_alloc", air)
    i = 3 # illuminated leaf
    result = buffers.results[i]
    reference = PlantSimEngine.kernel_step(buffers.trees[i], merge(EXT.EMPTY_LEAF, buffers.rows[i]),
        first(buffers.samples), constants, names)
    @assert reference.iter == result.iter
    @assert all(isapprox(reference[k], result[k]; rtol=2e-4, atol=3e-4) for k in EXT.LEAF_OUTPUTS)
    return (; result, air)
end

function check()
    laws = (Medlyn(0.03, 12.), ConstantGs(0., 0.15), Tuzet(0.03, 12., -1.5, 2., 30.))
    return map((Fvcb(α=0.24), ConstantAGs(10.))) do photo
        map(laws) do law
            report = inspect(law; photo)
            (; photo=nameof(typeof(photo)), law=nameof(typeof(law)), report.result.A,
                report.result.Gₛ, report.result.iter)
        end
    end
end

end

InspectLeafKernel.check()
