# Simulation Over Several Objects

This tutorial runs the same coupled PlantBiophysics model on two leaves. The
leaves share one weather sequence, while each keeps its own state and absorbed
radiation.

## Build a small plant

`Object` describes the entities in the simulation. Here a scene contains one
plant with a sunlit and a shaded leaf:

```@example several_objects
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates, DataFrames

weather = Weather([
    Atmosphere(T=20.0, Wind=1.0, P=101.3, Rh=0.65, duration=Hour(1)),
    Atmosphere(T=23.0, Wind=1.5, P=101.3, Rh=0.60, duration=Hour(1)),
    Atmosphere(T=25.0, Wind=2.0, P=101.3, Rh=0.55, duration=Hour(1)),
])

applications = (
    ModelSpec(Monteith(); name=:energy_balance, on=Many(scale=:Leaf)),
    ModelSpec(Fvcb(); name=:photosynthesis, on=Many(scale=:Leaf)),
    ModelSpec(Medlyn(0.03, 12.0); name=:stomatal_conductance, on=Many(scale=:Leaf)),
)

scene = CompositeModel(
    Object(:scene; scale=:Scene, kind=:scene),
    Object(:plant; scale=:Plant, kind=:plant, parent=:scene),
    Object(
        :sun_leaf;
        scale=:Leaf,
        kind=:plant,
        parent=:plant,
        status=Status(
            Ra_SW_f=20.0,
            sky_fraction=1.0,
            aPPFD=1500.0,
            d=0.03,
        ),
    ),
    Object(
        :shade_leaf;
        scale=:Leaf,
        kind=:plant,
        parent=:plant,
        status=Status(
            Ra_SW_f=8.0,
            sky_fraction=0.5,
            aPPFD=600.0,
            d=0.02,
        ),
    );
    applications=applications,
    environment=weather,
)

[(id=object.id, aPPFD=object.status.aPPFD) for
 object in model_objects(scene; scale=:Leaf)]
```

`Many(scale=:Leaf)` applies each model once to every leaf. Model parameters are
shared, while the two `Status` objects remain independent. Radiation is held
constant per leaf here; see [Simulation over several time steps](several_simulation.md)
for externally prescribed drivers that vary over time.

## Run every leaf over the shared weather

`outputs=:all` saves the calculated values for both leaves at each timestep.
As in the previous tutorial, we collect and reshape them into a table:

```@example several_objects
simulation = run!(scene; steps=length(weather), outputs=:all)

rows = collect_outputs(simulation; sink=DataFrame)
leaf_rows = subset(
    rows,
    :application_id => ByRow(==(:energy_balance)),
    :variable => ByRow(in((:Tₗ, :A, :Gₛ, :λE))),
)

leaf_results = unstack(
    DataFrames.select(leaf_rows, :timestep, :object_id, :variable, :value),
    [:timestep, :object_id],
    :variable,
    :value,
)
sort!(leaf_results, [:timestep, :object_id])
```

There is one row per leaf and timestep. Use `object_id` to distinguish
`:sun_leaf` from `:shade_leaf`. `Tₗ` is in °C, `A` in µmol CO₂ m⁻² s⁻¹,
`Gₛ` in mol CO₂ m⁻² s⁻¹, and `λE` in W m⁻², all fluxes per unit leaf area.
The latest state also remains available on each object:

```@example several_objects
Dict(
    object.id => (Tₗ=object.status.Tₗ, A=object.status.A, Gₛ=object.status.Gₛ)
    for object in model_objects(scene; scale=:Leaf)
)
```

## Run the same leaves on a GPU

With a version of PlantSimEngine that provides `run_kernel_batch!`, the
same three applications can run together on a GPU. The two leaves form
one Monteith batch per hour. Each row keeps its own inputs.

| Leaf | Photon flux `aPPFD` | Absorbed shortwave `Ra_SW_f` | Width `d` |
| --- | ---: | ---: | ---: |
| `:sun_leaf` | 1500 | 20 | 0.03 |
| `:shade_leaf` | 600 | 8 | 0.02 |

One GPU work item solves each leaf's energy balance. It calls `Fvcb`
and `Medlyn` during the iterations. The two leaves share the hour's
weather and keep separate trial temperatures and conductances.

Install a driver in your simulation project. Use `Metal` on Apple silicon,
or substitute `CUDA`, `AMDGPU` or `oneAPI` for your device. If the driver
leaves KernelAbstractions unloaded, add and import it too. Rebuild the
scene with the first code block above, then run this block in place of
the scalar simulation.

```julia
import Metal
const PSE = PlantSimEngine
PSE.available_devices()
gpu = run!(scene; steps=length(weather), outputs=:all, executor=PSE.GPU())
[(id, final_state(gpu, id).A) for id in (:sun_leaf, :shade_leaf)]
```

With `PSE.GPU()`, unsupported combinations can fall back to the CPU.
Use `PSE.GPU(strict=true)` to report an unavailable driver or a declined
Monteith batch as an error. Measure larger scenes before choosing a
threshold for `PSE.Auto`.

On NVIDIA, install CUDA.jl 6.6 or later in the 6.x series and replace
`import Metal` with `import CUDA`. CUDA.jl loads a compatible version of
KernelAbstractions. You can check the selected device with
`PSE.available_devices()`.

### Change the transport hypothesis

Reuse the same weather for two leaves. Select the electron transport model
and explicitly add the water and CO₂ pathways through the cuticle.
The example uses a mesophyll conductance of 0.3 mol CO₂ m⁻² s⁻¹.
Use `gm=Inf` for negligible mesophyll resistance.

```julia
transport = (
    ModelSpec(Monteith(maxiter=100); name=:energy_balance, on=Many(scale=:Leaf)),
    ModelSpec(JohnsonBerryThermal(gm=0.3); name=:photosynthesis, on=Many(scale=:Leaf)),
    ModelSpec(CuticularConductance(Medlyn(0.03, 12.); gcw=0.004);
              name=:stomatal_conductance, on=Many(scale=:Leaf)),
)
leaves = [Object(i; scale=:Leaf, status=Status(aPPFD=q,
    Ra_SW_f=0.45q, sky_fraction=0.8, d=0.03)) for (i, q) in enumerate((600., 1500.))]
canopy = CompositeModel(leaves...; applications=transport, environment=weather)
result = run!(canopy; steps=length(weather), executor=PSE.GPU(strict=true))
leaf = final_state(result, 2)
@assert isapprox(leaf.C꜀, leaf.Cᵢ - leaf.A / 0.3; atol=1e-4)
```

Monteith publishes chloroplast CO₂ (`C꜀`) from the accepted trial.
With `Fvcb`, `FvcbIter` or `ConstantAGs`, the model assumes negligible
mesophyll resistance and publishes `C꜀ = Cᵢ`. The conversion to the
cuticular model requires a stomatal intercept that excludes cuticular loss.
See [supported models and coupling limits](../extending/implement_a_model.md).

### Choose input types

Keep the ordinary `Float64` values used above. For the supported models,
the leaf extension accepts `Float32` or `Float64` parameters and prepares
`Float32` copies for the GPU. The simulation keeps its original storage
types. Reading the result back into a `Float64` status cannot recover the
precision lost in the device calculation.

Use the units declared by each model. For example, convert a leaf width
of 3 cm to `d=0.03` in metres. The current Monteith GPU method expects
plain scalar inputs. For [uncertainty propagation](uncertainty_propagation.md),
keep the particles and use the scalar calculation. If an input such as
`aPPFD` contains particles, the GPU method declines the batch. With
`PlantSimEngine.GPU()` the simulation can use the CPU and keep the samples.
Use `strict=true` to detect the decline.

Compare GPU results against fresh scalar runs with the same weather,
including the iteration count and the balance `Rn - H - λE`.
See [how to add a model](../extending/implement_a_model.md)
for supported combinations and [the driver example](https://github.com/VEZY/PlantBiophysics.jl/tree/44e4555fa75e083d0fedc38c1f0d26080a47cf29/test/gpu)
for a scene with two photosynthesis models.

### Run many independent light conditions in one batch

Suppose you want the response of **one leaf** to 2,000 light conditions.
If no model connects the leaves, each object can represent a separate
realization. Use the same `applications` and `weather` defined above.
At the first hour, all objects receive the same weather. Each one has
its own photon flux and corresponding absorbed radiation. The factor
0.45 is illustrative.

```julia
light = collect(range(1200.0, 1600.0; length=2000))

function ensemble(light)
    leaves = [Object(i; scale=:Leaf, status=Status(
        aPPFD=q, Ra_SW_f=0.45q, sky_fraction=0.8, d=0.03,
    )) for (i, q) in enumerate(light)]
    return CompositeModel(leaves...; applications, environment=weather)
end

scalar = run!(ensemble(light); steps=1)
device = run!(ensemble(light); steps=1, executor=PSE.GPU(strict=true))
assimilation = [final_state(device, i).A for i in eachindex(light)]
@assert all(eachindex(light)) do i
    isapprox(assimilation[i], final_state(scalar, i).A; atol=3e-4, rtol=2e-4)
end
extrema(assimilation)
```

This grid illustrates the calculation. To propagate uncertainty, replace
the grid with samples from your chosen distribution. Match every other
uncertain input to the same draw index, and preserve that pairing through
time. Each GPU work item can follow its own convergence path. Compare
individual results before summarizing the distribution.

These 2,000 objects represent alternatives. Summing their fluxes would
give a meaningless canopy total. If plants interact through shading,
resource sharing or feedback, run a separate complete scene for each
joint draw.

### Optional diagnostics

To count batches, enable `performance=true` on a separate run. This
records timings and counters, which are off by default. Here we expect
one scheduled Monteith batch per hour for all 2,000 objects.

```julia
probe = run!(ensemble(light); steps=length(weather),
             executor=PSE.GPU(strict=true), performance=true)
counts = PSE.Advanced.runtime_performance(probe).counts
@assert counts[:scheduled_gpu_batches] == length(weather)
```

## When a model needs values from other objects

The two leaves above only share their weather. If you later add a model that
combines leaf results at plant scale, it needs to know which leaves belong
to that plant. PlantSimEngine provides selectors for this:

- `Self()` means only the object where the consuming application runs, this is the default.
- `Subtree()` means that object and its descendants. A plant-scale model uses
  `Many(scale=:Leaf, within=Subtree(), var=:A)` to read only its own leaves.
- `SceneScope()` searches the complete scene and is appropriate for a
  scene-scale aggregate.

The leaf assimilation rates above are per unit leaf area. To calculate a
whole-plant assimilation rate, multiply each rate by its leaf area before
adding them. Simply adding the rates would not give a whole-plant total.
See [PlantSimEngine's coupling guide](https://virtualplantlab.github.io/PlantSimEngine.jl/stable/guides/coupling/)
when you need to implement this type of model.

Continue with [Whole-plant simulation from an MTG](mtg_simulation.md) to adapt
an existing plant topology to the same applications.
