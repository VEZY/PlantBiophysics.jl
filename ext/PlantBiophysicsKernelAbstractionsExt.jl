module PlantBiophysicsKernelAbstractionsExt

import PlantBiophysics as PB
import PlantMeteo as PM
import PlantSimEngine as PSE
import KernelAbstractions

# PlantSimEngine 0.15 and releases without batch execution stay scalar.
if isdefined(PSE, :local_trials) && isdefined(PSE, :kernel_step!) && isdefined(PSE, :gpu_vector)
    include("leaf_inputs.jl")
    include("leaf_batch.jl")
end

end
