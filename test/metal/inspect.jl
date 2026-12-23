module InspectLeafKernel

using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates
import Metal, KernelAbstractions
const EXT = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)

# Capture the Apple intermediate representation for one batch launch.
# The return value also keeps the complete listing for manual inspection.
function inspect(law)
    env = Atmosphere(T=25., Wind=1.5, P=101.3, Rh=0.65, duration=Hour(1))
    row = EXT._leaf_input(Monteith(maxiter=100), Fvcb(α=0.24), law, env,
        900., 405., 0.8, 0.03, -1.0)
    constants = EXT._leaf_constants(PlantMeteo.Constants())
    buffers = EXT._buffers(Metal.MetalBackend(), [row.model], row.environment)
    buffers.rows[1] = NamedTuple{keys(EXT.EMPTY_INPUT)}(row.status)
    buffers.samples[1] = row.environment
    names = Val(EXT.LEAF_OUTPUTS)
    io = IOBuffer()
    Metal.@device_code_air io=io EXT._compute!(buffers, true, constants)
    air = String(take!(io))
    kernels = filter(s -> startswith(s, "!air.kernel ="), split(air, '\n'))
    @assert length(kernels) == 1 && occursin(r"^!air.kernel = !\{!\d+\}$", only(kernels))
    @assert !occursin("gpu_gc_pool_alloc", air)
    result = only(buffers.results)
    reference = PlantSimEngine.kernel_step(row.model, row.status, row.environment, constants, names)
    @assert reference.iter == result.iter
    @assert all(isapprox(reference[k], result[k]; rtol=2e-4, atol=3e-4) for k in EXT.LEAF_OUTPUTS)
    return (; result, air)
end

function check()
    laws = (Medlyn(0.03, 12.), ConstantGs(0., 0.15), Tuzet(0.03, 12., -1.5, 2., 30.))
    return map(laws) do law
        report = inspect(law)
        (; law=nameof(typeof(law)), report.result.A, report.result.Gₛ, report.result.iter)
    end
end

end

InspectLeafKernel.check()
