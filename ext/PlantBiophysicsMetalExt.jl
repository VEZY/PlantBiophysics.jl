module PlantBiophysicsMetalExt

import PlantBiophysics as PB
import PlantMeteo as PM
import PlantSimEngine as PSE
import Metal
import KernelAbstractions

# PlantSimEngine 0.15 and releases without batch execution stay scalar.
if isdefined(PSE, :KernelModel)
    include("leaf_inputs.jl")
    include("leaf_batch.jl")
end

end
