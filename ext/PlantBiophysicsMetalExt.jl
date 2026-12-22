module PlantBiophysicsMetalExt

import PlantBiophysics as PB
import PlantMeteo as PM
import PlantSimEngine as PSE
import Metal
import KernelAbstractions
using KernelAbstractions: @kernel, @index

# PlantSimEngine 0.15 and releases without batch execution stay scalar.
if isdefined(PSE, :ModelBatch)
    include("leaf_kernel.jl")
    include("leaf_batch.jl")
end

end
