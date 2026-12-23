# Run a leaf energy balance on an Apple GPU

For the shared kernel and the other drivers, see the [GPU smoke test](../gpu/README.md).

Use Julia 1.12 or later on Apple silicon. Start Julia with this directory as
the active project. The project selects the local PlantBiophysics checkout
and the experimental batch API from PlantSimEngine PR 257.

```julia
using Pkg
Pkg.instantiate()
import Metal
include("../gpu/scene.jl")
PlantSimEngine.available_devices()

law = Medlyn(0.03, 12.)
cpu = run!(leaf_scene(law))
gpu = run!(leaf_scene(law); executor=PlantSimEngine.GPU(strict=true), performance=true)
(final_state(cpu, 3).A, final_state(gpu, 3).A)
PlantSimEngine.Advanced.runtime_performance(gpu).counts[:scheduled_gpu_batches]
```

The example keeps Monteith, Fvcb and the stomatal model in one ordinary
`CompositeModelTemplate`. The two nested trials inside Monteith stay
unpublished. One Metal work item runs the full iteration for one leaf.
Only the 14 Monteith outputs are written back. The kernel uses Float32
throughout, even when the host model uses Float64. The error depends on the
inputs and the convergence threshold.

## Inspect the compiled calculation

Run `include("inspect.jl")` to compile the three combinations and check
that Metal emits one kernel entry per launch without a call to
`gpu_gc_pool_alloc` in the Apple intermediate representation.
This also compares all 14 outputs with `PlantSimEngine.kernel_step` on the
CPU using the same Float32 inputs. Inspect the Apple intermediate
representation with `InspectLeafKernel.inspect(law).air`.

The batch adapter in `ext/leaf_batch.jl` resolves two local trials through
PlantSimEngine and packs their parameters. In `ext/leaf_inputs.jl` the adapter
constructs a tree with the call names used by the scientific methods.

```julia
stomata = PlantSimEngine.KernelModel(law)
photo = PlantSimEngine.KernelModel(Fvcb(); stomatal_conductance=stomata)
tree = PlantSimEngine.KernelModel(Monteith(); photosynthesis=photo)
```

This illustrates the tree before conversion to device precision. The actual
adapter packs Float32 parameters. PlantSimEngine runs the original Monteith
`run!` on a private status for each leaf. Its ordinary `run_call!` evaluates
Fvcb, which calls the chosen stomatal method. Both trials update the same
state within the work item. The adapter checks every result and records
the trials on the host before updating the live statuses.

PlantSimEngine binds both child calls before stepping the simulation.
On the first invocation of a scheduled batch, `PSE.local_trials` checks
that each leaf can run the chain on its own local state. The engine
retains these links for surviving leaves. Adding a leaf to one template
leaves other templates' workspaces intact. A replacement at the same batch
size still receives its own parameters and local calls.

Device arrays reserve 25% extra slots, with at least 16 spare slots.
A host copy of the converted model trees lets the adapter fill a gap with
a surviving leaf from the end of the array. The adapter tracks which leaf
owns each slot and copies the changed ranges. Exceeding capacity allocates
larger arrays and copies the active trees once. The kernel always launches
one work item per active leaf. A full rebind without a reliable list of
changed targets rebuilds the workspace.

The adapter keeps immutable Float32 model trees on the device. Each step
it reads irradiance, absorbed shortwave radiation, sky fraction, leaf
width and, for Tuzet, leaf water potential. The kernel initializes the
remaining status fields in private storage. A common weather sample is
passed once to the whole launch. When weather varies across leaves the
kernel reads an array of individual samples. This decision is made afresh
on every step.

If any leaf needs the scalar path, the adapter returns
`PSE.BatchUnavailable()` before launching any group. After validating all
outputs it records the two trials per leaf with `PSE.record_trials!`
and writes the results into the original statuses.

## Change the conductance law

```julia
scene = canopy(
    leaf_tree(:a, 1:8, Medlyn(0.03, 12.)),
    leaf_tree(:b, 9:12, ConstantGs(0., 0.15)),
    leaf_tree(:c, 13:16, Tuzet(0.03, 12., -1.5, 2., 30.)),
)
mixed = run!(scene; executor=PlantSimEngine.GPU(), performance=true)
final_state(mixed, 10).Gₛ
```

These three laws have different input requirements. Assign each its own
template. Within a template, use `Override` to change the parameters of an
individual leaf while preserving the model interface. See `runtests.jl` for a
leaf with a different Rubisco capacity.

The optional extension accepts local Fvcb calls with Medlyn, ConstantGs or
Tuzet and ordinary floating-point model parameters. Other photosynthesis
models, nonlocal calls and child inputs requiring temporal materialization
follow the scalar implementation. A non-finite device result raises an error
before the extension changes any leaf status. The engine never replays a
partially executed kernel.

Run `include("runtests.jl")` to check two steps of output history for each law,
the mixed scene, a parameter override, and scalar fallback with FvcbIter.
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

## Time a mixed stand

```julia
include("agroforestry.jl")
AgroforestryTiming.measure(12; repeats=1)
map(AgroforestryTiming.measure, (10_000, 100_000))
```

This synthetic scene uses interleaved cacao, coffee and shade trees, with up
to 256 leaves per plant. A shared `ConstantAbsorption` runs on the CPU and
updates irradiance at each hour. The two crop species use Medlyn with
different slopes and the shade trees use ConstantGs. The weather cycles
through four combinations of light, humidity and temperature. The parameters
illustrate coupling and have no species calibration or geometric shading.

Two ordinary Monteith applications select the two call trees. The crop
application selects `species=(:cacao, :coffee)` and the shade application
selects `species=:shade`. This yields two GPU batches per step even when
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

A separate cycle compares all 14 Monteith outputs for every leaf and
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
