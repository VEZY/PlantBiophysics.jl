# Run a leaf energy balance on an Apple GPU

This project exercises the shared PlantSimEngine kernel on Apple silicon.
See the [GPU example](../gpu/README.md) to use another driver or to put
two photosynthesis models in the same scene.

Use Julia 1.12 or later on Apple silicon. Start Julia with this directory as
the active project. The project selects the local PlantBiophysics checkout
and a registered PlantSimEngine release with GPU support (0.16.1 or later).

```julia
using Pkg
Pkg.instantiate()
import Metal
include("../gpu/scene.jl")
PlantSimEngine.available_devices()

law = Medlyn(0.03, 12.)
cpu = run!(leaf_scene(law))
gpu = run!(leaf_scene(law); executor=PlantSimEngine.GPU())
(final_state(cpu, 3).A, final_state(gpu, 3).A)
```

The example keeps Monteith, Fvcb and the stomatal model in one ordinary
`CompositeModelTemplate`. The two nested trials inside Monteith stay
unpublished. One Metal work item runs the full iteration for one leaf.
Only the Monteith outputs are written back. The kernel uses Float32
throughout, even when the host model uses Float64. The error depends on the
inputs and the convergence threshold.

## Change the photosynthesis model

To keep Medlyn and force net assimilation instead of calculating it
with Fvcb, change the `photo` argument in the template.

```julia
forced = run!(leaf_scene(law; n=4, photo=ConstantAGs(10.));
    executor=PlantSimEngine.GPU(strict=true))
@assert final_state(forced, 3).A == 10.
final_state(forced, 3).Gₛ
```

The [scene helper](../gpu/scene.jl) leaves out `aPPFD` when you prescribe
assimilation with ConstantAGs. Monteith still uses absorbed shortwave
radiation (`Ra_SW_f`) for the energy balance.

## Change the conductance law

```julia
scene = canopy(
    leaf_tree(:a, 1:8, Medlyn(0.03, 12.)),
    leaf_tree(:b, 9:12, ConstantGs(0., 0.15)),
    leaf_tree(:c, 13:16, Tuzet(0.03, 12., -1.5, 2., 30.)),
)
mixed = run!(scene; executor=PlantSimEngine.GPU(strict=true))
final_state(mixed, 10).Gₛ
```

These three laws have different input requirements. Assign each its own
template. Within a template, use `Override` to change the parameters of an
individual leaf while preserving the model interface. See `runtests.jl` for a
leaf with a different Rubisco capacity.

## What runs on the GPU

The [Monteith batch method](../../ext/leaf_batch.jl) passes the batch to
`PlantSimEngine.run_kernel_batch!`. PlantSimEngine follows the resolved
local calls from Monteith to photosynthesis and stomatal conductance.
It constructs and caches each leaf's model tree, groups compatible trees
and launches its generic kernel. The scalar `run!` methods share a private
status throughout one leaf's iterations. The engine validates all results
in the batch before recording the trials and updating the live statuses.

[PlantBiophysics](../../ext/leaf_inputs.jl) specifies how to convert each
supported model and collect its external inputs. Every step reads absorbed
shortwave radiation, sky fraction and leaf width for Monteith. Fvcb adds
`aPPFD`, and Tuzet adds leaf water potential (`Ψₗ`). The engine sends
one weather sample for a shared environment or individual samples when
weather varies among leaves.

The engine keeps the converted models on the GPU across steps. Device
arrays reserve 25% extra slots, with at least 16 spare slots. During
growth the engine reuses unchanged bindings and transfers the changed
ranges. Removing a leaf can fill a gap with the last active leaf. A
replacement at the same batch size receives its own parameters and
local calls. Exceeding capacity reallocates the arrays. A full rebind
without a reliable list of changed targets rebuilds the workspace.

See the [device model table](../../docs/src/extending/implement_a_model.md)
for supported processes. Use Float32 or Float64 parameters. With `GPU()`,
custom laws without a device method, nonlocal calls and child inputs requiring
temporal materialization fall back to scalar execution. With
`GPU(strict=true)`, a declined Monteith batch raises an error.
A non-finite device result raises an error before any leaf in that
batch is updated. The engine never replays a partially executed kernel.

## Inspect the compiled calculation

Run `include("inspect.jl")` to compile Fvcb and ConstantAGs with all
three stomatal laws. For each of the six combinations the script checks
that Metal emits one kernel entry per launch without a call to
`gpu_gc_pool_alloc` in the Apple intermediate representation. For one
leaf it compares all outputs with `PlantSimEngine.kernel_step` on the
CPU using the same Float32 inputs. To inspect the two calculations
with Medlyn, use `InspectLeafKernel.inspect(law).air` and
`InspectLeafKernel.inspect(law; photo=ConstantAGs(10.)).air`.

Run `include("runtests.jl")` to check two steps of output history for each law,
the mixed scene, a parameter override, and scalar fallback with Float16 model parameters.
The lifecycle test changes the irradiance, then replaces a leaf while
keeping the number of objects fixed. It checks continued GPU execution.
The spatial test changes two cells from shared to distinct weather and back.
The Tuzet test changes leaf width, sky fraction and water potential together.
The last test advances 2,048 leaves for 64 steps to check repeated launches.
The synthetic cases check agreement under four light levels including darkness.
They do not establish accuracy across the full parameter or weather range.

## Time a warm simulation step

Run `include("timing.jl")` for the Medlyn scene with 131 and 2,048 leaves.
The CPU and GPU columns report median milliseconds per simulation step
over nine samples of four steps each, alternating execution order.
Each sample uses one `continue!(sim; steps=4)` call. Both paths use default
output retention. The first compilation and initial scene preparation are
excluded. The GPU path includes checking the prepared links, packing the inputs,
transfers, synchronization and updating each leaf.

The separate `packed_ms` measurement starts with resident model trees and packed inputs
and ends with an array of device results on the host. It isolates the Metal
work and transfers. Compare `cpu_ms` and `gpu_ms` for wall time in a simulation.

To compare a small and a large batch for the same transport hypothesis,
use the following after loading `timing.jl` and the scene helper above.
Omit `photo` and `law` for the default Fvcb and Medlyn combination.
The benchmark checks every Monteith output and convergence after timing.

```julia
photo = JohnsonBerryThermal(base=Fvcb(α=0.24), gm=0.3)
law = CuticularConductance(Medlyn(0.03, 12.); gcw=0.004)
[LeafMetalTiming.measure(n; steps=3, repeats=7, photo, law) for n in (64, 4096)]
```

## Time a mixed stand

```julia
include("agroforestry.jl")
AgroforestryTiming.measure(12; repeats=1)
map(AgroforestryTiming.measure, (10_000, 100_000))
```

This synthetic scene uses interleaved cacao, coffee and shade trees, with up
to 256 leaves per plant. A shared `ConstantAbsorption` updates irradiance
on the selected executor each hour. The two crop species use Medlyn with
different slopes and the shade trees use ConstantGs. The weather cycles
through four combinations of light, humidity and temperature. The parameters
illustrate coupling and have no species calibration or geometric shading.

Two ordinary Monteith applications select the two call trees. The crop
application selects `species=(:cacao, :coffee)` and the shade application
selects `species=:shade`. Together with the shared radiation batch this
yields three GPU batches per step even when
the object IDs alternate between species. A single application spanning
alternating call trees may produce thousands of tiny contiguous batches.
PlantSimEngine preserves the order of the application's targets.

The default run measures the median of five warm four-hour cycles, in
milliseconds per hour of simulation. Each executor gets a fresh scene.
Scene construction, compilation, result checks and the instrumented run
are outside the timer. The time includes the light model, preparation,
device work, synchronization and updating the live leaf states.
The largest scene can use several GB of memory.

`cpu_bytes` and `gpu_bytes` report median Julia heap allocations per step
for the same timed cycles. These counts exclude device memory. Compare
them across scene sizes to detect per-leaf allocations on the host.

A separate cycle compares all Monteith outputs for every leaf and
hour with scalar Float64 results. Iteration counts must match. Floating
point checks use `rtol=2e-4` and `atol=3e-4`, except for sensible heat
near zero where cancellation in Float32 warrants an absolute tolerance
of 0.001 W m⁻². The maximum absolute residual of `Rn - H - λE` must stay
below 0.0001 W m⁻². The result includes the largest errors in assimilation
and sensible heat, the residual and the number of GPU batches.

## Time a growing scene

After loading `agroforestry.jl`, compare the same changes with both executors.

```julia
AgroforestryTiming.growth(10_000)
AgroforestryTiming.growth(10_000; executor=nothing)
```

Each four-hour cycle adds organs before hour two and removes them before
hour four. The unchanged cycle gives a baseline at the same light levels.
The branch has no leaf model. The other cases add one or 100 cacao leaves.
Each number is the median of seven warm calls to `continue!` for one hour.
It includes the binding refresh and the simulation step. Registering and
removing the objects themselves happens outside the timer. Compaction and
updates to structural indices can still scale with the number of objects.
