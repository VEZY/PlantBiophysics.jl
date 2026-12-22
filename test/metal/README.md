# Run a leaf energy balance on an Apple GPU

Use Julia 1.12 or later on Apple silicon. Start Julia with this directory as
the active project. The project selects the local PlantBiophysics checkout
and the experimental batch API from PlantSimEngine PR 257.

```julia
using Pkg
Pkg.instantiate()
import KernelAbstractions, Metal
include("scene.jl")

law = Medlyn(0.03, 12.)
cpu = run!(leaf_scene(law))
gpu = run!(leaf_scene(law); executor=PlantSimEngine.GPU(), performance=true)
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
that Metal emits one kernel entry per launch with no per-leaf heap allocation. Inspect the Apple intermediate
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
The last test advances 2,048 leaves for 64 steps to check repeated launches.
The synthetic cases check agreement under four light levels including darkness.
They do not establish accuracy across the full parameter or weather range.

## Time a warm simulation step

Run `include("timing.jl")` for the Medlyn scene with 131 and 2,048 leaves.
The CPU and GPU columns report median milliseconds per simulation step
over nine samples of four steps each, alternating execution order.
Each sample uses one `continue!(sim; steps=4)` call. Both paths use default
output retention. The first compilation and initial scene preparation are
excluded. The GPU path includes resolving the child models, packing the
inputs, transfers, synchronization and updating each leaf.

The separate `packed_ms` measurement starts with the inputs already packed
and ends with an array of device results on the host. It isolates the Metal
work and transfers. Compare `cpu_ms` and `gpu_ms` for wall time in a simulation.
