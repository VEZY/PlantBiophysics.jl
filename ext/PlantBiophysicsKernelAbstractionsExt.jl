module PlantBiophysicsKernelAbstractionsExt

import PlantBiophysics as PB
import PlantMeteo as PM
import PlantSimEngine as PSE
import KernelAbstractions

# PlantSimEngine 0.15 and releases without batch execution stay scalar.
if isdefined(PSE, :run_kernel_batch!)
    include("leaf_batch.jl")
    include("leaf_inputs.jl")
    include("c4.jl")
    include("dynamic.jl")
    include("iterative.jl")
    include("light_models.jl")
end

end
