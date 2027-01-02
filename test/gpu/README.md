# Run coupled leaf models on a GPU

Keep the same `CompositeModel` on the CPU and GPU. PlantSimEngine follows
the calls from Monteith to photosynthesis and stomatal conductance
and runs the three models together for each leaf.

## Set up the example

Use PlantSimEngine 0.16.1 or later. Start with an empty Julia project and
set the working directory to the PlantBiophysics checkout root.
Install the packages in that project once.

```julia
using Pkg
Pkg.develop(path=".")
Pkg.add(["PlantSimEngine", "PlantMeteo", "Metal"])
```

This example uses Metal on Apple silicon. The engine also accepts
`CUDA`, `AMDGPU` and `oneAPI`. To try another driver, replace `Metal`
in the installation and import steps. The original leaf tests have run on
Apple silicon and an NVIDIA A100. On NVIDIA, the tested combination was
CUDA.jl 6.6.0 with KernelAbstractions.jl 0.10.9.

```julia
import Metal
include("test/gpu/scene.jl")
const PSE = PlantSimEngine
PSE.available_devices()
law = Medlyn(0.03, 12.)
executor = PSE.GPU()
sim = run!(leaf_scene(law; n=4, photo=Fvcb(α=0.24)); executor)
final_state(sim, 3).A
```

PlantBiophysics uses a single optional KernelAbstractions extension. Recent
drivers load KernelAbstractions themselves. If your driver version leaves
it unloaded, add it to the project and run `import KernelAbstractions`.
Use `PSE.GPU(:CUDA; strict=true)`, for example, if several drivers are active.
Omit the executor to run the scalar reference. `PSE.GPU()` allows CPU
fallback. Use `PSE.GPU(strict=true)` to report a missing driver or
a declined Monteith batch as an error.

## Change photosynthesis and keep Medlyn

Pass `ConstantAGs(10.)` to the same [scene helper](scene.jl) to prescribe
net assimilation at 10 μmol CO₂ m⁻² s⁻¹. The helper omits `aPPFD` for
these leaves. Monteith still needs absorbed shortwave radiation
(`Ra_SW_f`) for the energy balance.

```julia
forced = run!(leaf_scene(law; n=4, photo=ConstantAGs(10.)); executor)
@assert final_state(forced, 3).A == 10.
(final_state(sim, 3).Gₛ, final_state(forced, 3).Gₛ)
```

You can also put both templates in one scene. Here the two plants share
Medlyn, while one uses Fvcb and the other prescribes assimilation.

```julia
scene = canopy(
    leaf_tree(:light_response, 1:4, law; photo=Fvcb(α=0.24)),
    leaf_tree(:forced, 5:8, law; photo=ConstantAGs(10.)),
)
mixed = run!(scene; executor)
(final_state(mixed, 3).A, final_state(mixed, 7).A)
```

Each template declares the three models with ordinary `ModelSpec` entries.
The [Monteith batch method](../../ext/leaf_batch.jl) calls
`PlantSimEngine.run_kernel_batch!`. The engine builds the model tree from
the resolved local calls and specializes its generic kernel for each
combination of model types. [PlantBiophysics](../../ext/leaf_inputs.jl)
specifies how to convert each supported model and its inputs to device
precision. New model types need compatible scalar methods and conversions.

## Optional diagnostics

Use `performance=true` only when you want counters and timings. For
example, check that the four leaves below share one scheduled GPU batch.

```julia
probe = run!(leaf_scene(law; n=4); executor=PSE.GPU(strict=true), performance=true)
@assert PSE.Advanced.runtime_performance(probe).counts[:scheduled_gpu_batches] == 1
```

## Check the selected backend

Start a fresh session in that project. Set the name to the driver you installed.

```julia
ENV["PLANTBIOPHYSICS_GPU"] = "Metal"
include("test/gpu/runtests.jl")
```

The test imports the selected driver, verifies the backend of the device
buffers and compares all Monteith outputs with scalar Float64 results.
It exercises Fvcb and ConstantAGs with Medlyn, ConstantGs and Tuzet, then the two
photosynthesis models with Medlyn in one scene, including a per-leaf
override of the prescribed assimilation. It also checks CPU fallback
for Float16 parameters and the strict-mode error. A longer run advances
2,048 leaves for 64 steps to catch device memory exhaustion that small
scenes can miss. Additional cases exercise
light interception, organ respiration, standalone gas exchange, and the four
transport models coupled to Monteith through a cuticular pathway.
The [C₄ tests](c4.jl) cover prescribed and coupled CO₂, both with and
without mesophyll resistance. The [steady tests](steady.jl) pass water
conductance from Buckley to SteadyLeafEnergy. The [dynamic tests](dynamic.jl)
check the carbon budget and stomatal relaxation over multiple steps.
The [Metal tests](../metal/README.md) cover growth, spatial weather,
compiled kernel inspection and timing. Run the common test on each target
GPU before claiming hardware support.
