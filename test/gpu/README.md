# Run the leaf kernel with your GPU driver

Use this PlantBiophysics checkout and the matching [PlantSimEngine batch API](https://github.com/VirtualPlantLab/PlantSimEngine.jl/pull/257).
From the checkout root, use a fresh Julia project with PlantSimEngine, PlantBiophysics,
PlantMeteo and one GPU driver. For example, with the two checkouts side by side,
install the packages in that project once.

```julia
using Pkg
Pkg.develop(path="../PlantSimEngine")
Pkg.develop(path=".")
Pkg.add(["PlantMeteo", "Metal"])
```

Replace `Metal` by `CUDA`, `AMDGPU` or `oneAPI` for the corresponding hardware.
Run this example with the same driver.

```julia
import Metal
include("test/gpu/scene.jl")
const PSE = PlantSimEngine
PSE.available_devices()
sim = run!(leaf_scene(Medlyn(0.03, 12.)); executor=PSE.GPU(strict=true), performance=true)
get(PSE.Advanced.runtime_performance(sim).counts, :scheduled_gpu_batches, 0)
final_state(sim, 3).A
```

PlantBiophysics uses a single optional KernelAbstractions extension. Recent
drivers load KernelAbstractions themselves. If your driver version leaves
it unloaded, add it to the project and run `import KernelAbstractions`.
Use `PSE.GPU(:CUDA; strict=true)`, for example, if several drivers are active.
Omit the executor to run the scalar reference.

## Check the selected backend

Start a fresh session in that project. Set the name to the driver you installed.

```julia
ENV["PLANTBIOPHYSICS_GPU"] = "Metal"
include("test/gpu/runtests.jl")
```

The test imports the selected driver, verifies the backend of the device
buffers and checks all 14 Monteith outputs for four leaves against scalar
Float64 results. It exercises Medlyn, ConstantGs and Tuzet with Fvcb. It
also verifies CPU fallback for FvcbIter and the strict-mode error.
The [Metal tests](../metal/README.md) cover growth, spatial weather,
compiled kernel inspection and timing. Run the common test on each target
GPU before claiming hardware support.
