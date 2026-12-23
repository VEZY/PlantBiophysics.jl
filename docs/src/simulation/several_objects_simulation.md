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
gpu = run!(scene; steps=length(weather), outputs=:all,
           executor=PSE.GPU(strict=true), performance=true)
counts = PSE.Advanced.runtime_performance(gpu).counts
@assert counts[:scheduled_gpu_batches] == length(weather)
[(id, final_state(gpu, id).A) for id in (:sun_leaf, :shade_leaf)]
```

The check expects three scheduled GPU batches for the three hours.
Two leaves are enough to check execution. Measure larger scenes before
choosing a threshold for `PSE.Auto`. Strict mode reports an unavailable
driver or a declined Monteith batch. With `PSE.GPU()`, unsupported
combinations can fall back to the CPU.

The leaf calculation uses `Float32` on the device. Compare the results
against fresh scalar runs with the same weather, including the iteration
count and the balance `Rn - H - λE`. See [how to add a model](../extending/implement_a_model.md)
for supported combinations and [the driver example](https://github.com/VEZY/PlantBiophysics.jl/tree/aaf0bbf0504e56f24061d5677116c4790c74bf67/test/gpu)
for a scene with two photosynthesis models.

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
