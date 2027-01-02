# [Implement a Model](@id model_implementation_page)

You can add an alternative model without changing PlantBiophysics itself.
This tutorial implements a Ball–Berry-style stomatal-conductance model,
then runs it on a leaf.

The process already exists, so our model will inherit from
`AbstractStomatal_ConductanceModel`. A different set of equations for the same
process does not require a new process; see [Implement a process](implement_a_process.md)
when the biological or physical question itself is new.

## Start from the equation

The example uses

```math
G_s = \max\left(g_{s,\min},\; g_0 + g_1\frac{Rh}{C_s}A\right).
```

`A` is net assimilation (µmol CO₂ m⁻² s⁻¹), `Cₛ` is leaf-surface CO₂
concentration (µmol mol⁻¹), and `Rh` is relative humidity as a fraction.
`Gₛ`, `g0`, and `gs_min` are in mol CO₂ m⁻² s⁻¹; `g1` is dimensionless.
Here we use air relative humidity for the humidity term.
The parameter values below are illustrative, not a calibrated species
parameterization, and the conductance convention is for CO₂.

## Store the parameters

A Julia `struct` names the model and stores its fixed parameters:

```@example new_model
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

struct BandB{T} <: AbstractStomatal_ConductanceModel
    g0::T
    g1::T
    gs_min::T
end
```

The parent type identifies the process. `{T}` lets Julia retain the numeric
type of the supplied parameters instead of forcing every value to `Float64`.
We add a keyword constructor that promotes mixed input types to a common type:

```@example new_model
BandB(; g0, g1, gs_min=0.001) = BandB(promote(g0, g1, gs_min)...)

stomata = BandB(g0=0, g1=2.0)
(process(stomata), stomata.g0, stomata.gs_min)
```

Here the integer `0` becomes `0.0`, and `gs_min` receives its default.

## Declare what the model reads and calculates

The model reads assimilation and surface CO₂ from the leaf's `Status`. It
reads relative humidity from the weather and writes stomatal conductance:

```@example new_model
PlantSimEngine.inputs_(::BandB) = (A=Required(Real), Cₛ=Required(Real))
PlantSimEngine.outputs_(model::BandB) = (Gₛ=zero(model.g0), Gₗw=zero(model.g0))
PlantSimEngine.variable_contracts_(::BandB) = (
    Gₛ=PlantBiophysics.STOMATAL_CO2_CONDUCTANCE_CONTRACT,
    Gₗw=PlantBiophysics.LEAF_WATER_CONDUCTANCE_CONTRACT,
)
PlantSimEngine.environment_inputs_(::BandB) = (Rh=0.0,)
PlantSimEngine.environment_outputs_(::BandB) = NamedTuple()

(inputs(stomata), environment_inputs(stomata), outputs(stomata))
```

`Required(Real)` means the simulation must supply a numeric value, either
explicitly or from another model. The zero in `outputs_` initializes storage;
`run!` will replace it with the calculated result. The `Rh=0.0` declaration
identifies a required weather field; it does not substitute zero humidity
when weather is missing.

## Implement the calculation

Stomatal models in PlantBiophysics share the calculation
`max(gs_min, g0 + closure * A)`. They provide a `gs_closure` method for the
model-specific multiplier of assimilation. Photosynthesis models can also
use this method while solving assimilation and conductance together.

For our equation, the multiplier is `g1 * Rh / Cₛ`:

```@example new_model
function PlantBiophysics.gs_closure(
    model::BandB, status, environment, constants=nothing, context=nothing,
)
    return model.g1 * environment.Rh / status.Cₛ
end
```

The shared stomatal `run!` method already applies this multiplier and the
minimum conductance and writes the water conductance `Gₗw` using
`constants.Gsc_to_Gsw`, so `BandB` needs no new `run!` method. Prefixing the
function with `PlantBiophysics.` extends the package's function rather than
creating an unrelated function with the same name.

For other processes, implement the one-timestep method yourself:

```julia
function PlantSimEngine.run!(model::YourModel, status, environment, constants, context)
    # Read parameters from model, changing values from status,
    # weather from environment, and physical constants from constants.
    # Assign every output declared in outputs_.
    return nothing
end
```

`YourModel` is a placeholder here. Keep the scientific equations in this
method; PlantSimEngine handles applying them to objects and timesteps.

## Check the equation, then run a simulation

Start with a direct calculation so that you can compare it with the equation:

```@example new_model
meteo = Atmosphere(T=20.0, Wind=1.0, P=101.3, Rh=0.65, duration=Hour(1))
status = Status(A=20.0, Cₛ=400.0, Gₛ=0.0, Gₗw=0.0)
run!(stomata, status, meteo, PlantMeteo.Constants(), nothing)
expected = max(stomata.gs_min, stomata.g0 + stomata.g1 * meteo.Rh / status.Cₛ * status.A)
@assert isapprox(status.Gₛ, expected)
status.Gₛ
```

Then assemble the model exactly as you would use a built-in model:

```@example new_model
scene = CompositeModel(
    stomata;
    status=Status(A=20.0, Cₛ=400.0),
    environment=meteo,
)
run!(scene)
only(model_objects(scene)).status.Gₛ
```

The direct and scene calculations should agree. For a model you intend to
reuse, also test parameter ranges, missing inputs, and the numerical types
that you claim to support. `Authoring.validate_model(stomata)` checks the
model's declarations; it does not validate the biological hypothesis.

## Use it with photosynthesis

The same `BandB` instance can replace `Medlyn` in a coupled leaf example.
Here [`Fvcb`](@ref) supplies assimilation, so we no longer prescribe `A`:

```@example new_model
coupled_scene = CompositeModel(
    Fvcb(),
    stomata;
    status=Status(Tₗ=25.0, aPPFD=1000.0, Cₛ=400.0),
    environment=meteo,
)
run!(coupled_scene)
leaf = only(model_objects(coupled_scene))
(A=leaf.status.A, Gₛ=leaf.status.Gₛ, Cᵢ=leaf.status.Cᵢ)
```

This works because `BandB` provides the stomatal methods and fields that
`Fvcb` uses. Sharing an abstract process type alone does not guarantee that
two models are interchangeable: their variables, units, required weather,
and any called models must also agree.

A model that only **reads** another model's output declares that variable in
`inputs_`. A model that **calls** another model during its calculation also
declares the call with `dep`; [`Fvcb`](@ref) and [`Monteith`](@ref) are examples.
Those more advanced calls use `call_model`, `call_targets`, and `run_call!`
from PlantSimEngine, rather than calling a whole simulation again.

### Declare the analytical conductance law

The default [`gs_coupling`](@ref) method supplies `Fvcb` with
`(g0=model.g0, slope=gs_closure(...), gs_min=model.gs_min)`, using zero for
`gs_min` when that field is absent. `BandB` satisfies this contract: its slope
depends on humidity and surface CO₂, and remains independent of the current
assimilation `A`. Medlyn and Tuzet use the same interface.

An alternative model with a different parameter layout can implement
`PlantBiophysics.gs_coupling` explicitly. For example, a model that prescribes
conductance must declare a constant relation:

```julia
function PlantBiophysics.gs_coupling(
    model::YourPrescribedGs, status, environment, constants=nothing, context=nothing,
)
    conductance = model.Gₛ
    return (g0=conductance, slope=zero(conductance), gs_min=zero(conductance))
end
```

`YourPrescribedGs` is a placeholder for your own model type. Its `run!` method
must set `status.Gₛ` to that same prescribed conductance. If conductance is a
supplied status value instead of a parameter, read that input in both methods.
Declare the needed inputs and environmental variables in the usual way.
`ConstantGs` implements the fixed-conductance case directly.

The relation must match the model's standalone calculation for every tested
assimilation value, including negative and zero values. Do not recover a
constant conductance by dividing by `status.A`: that is undefined at zero
assimilation. If `gs_closure` itself depends on the current `A`, verify whether
the full response is affine; a genuinely nonlinear conductance law cannot be
represented by this analytical interface. Test the standalone law and the
coupled diffusion balance, including the conductance floor and darkness.

For a reusable model, document its units, area basis, assumptions, references,
and supported domain. Where connected models use `VariableContract`, declare
matching physical meanings with `variable_contracts_`; converting units or
area bases should be an explicit model step. The
[light-interception examples](../models/light.md) show why this matters.

The built-in implementations are useful starting points:
[`Medlyn`](@ref) for stomatal conductance, [`FvcbRaw`](@ref) for photosynthesis
without conductance coupling, and [`Monteith`](@ref) for coupled energy balance.

## Can this model run in a GPU batch?

The `BandB` model above works with scalar `Fvcb`. A batch containing
this custom model falls back to the CPU with `PlantSimEngine.GPU()`.
The built-in models use a shared optional KernelAbstractions extension.

| Calculation | Device models | Inputs and coupling |
| --- | --- | --- |
| Light | `Beer`, `BeerShortwave`, `ConstantAbsorption` | Incident irradiance and model-specific canopy inputs |
| Ground to leaf | `GroundToMeanLeafPPFD`, `GroundToMeanLeafShortwave` | Positive LAI and the corresponding absorbed ground flux |
| Prescribed carbon | `ConstantA`, `FvcbRaw`, `C4Raw` | Independent applications with a prescribed rate or intercellular CO₂ |
| Gas exchange | `Fvcb`, `FvcbIter`, `ConstantAGs` | Stomatal conductance on the same leaf |
| C₄ gas exchange | `C4` | Couples to Medlyn, Tuzet or ConstantGs, with optional mesophyll resistance |
| CO₂ transport | `FvcbMarquez`, `FvcbRectangularMarquez`, `JohnsonBerry`, `JohnsonBerryThermal` | Wrap the stomatal model in `CuticularConductance`, even for zero cuticle |
| Conductance | `Medlyn`, `Tuzet`, `ConstantGs`, `CuticularConductance` | Supply leaf water potential for Tuzet |
| Prescribed assimilation | `Buckley` | Supply `A`, `Aₘ`, `Dₗ` and atmospheric pressure |
| Time-dependent conductance | `StomatalDynamics` | Update the previous conductance once per interval towards `Gₛ` |
| CAM storage | `CAMCarbonBalance` | Update malate once per interval with prescribed fluxes |
| Energy balance | `Monteith` | Couples to the gas exchange or transport rows above |
| Steady temperature | `SteadyLeafEnergy` | Supply both conductances, e.g. `Gₗw` from Buckley and prescribed `Gbₕ` |
| Non-transpiring organ | `SurfaceEnergy` | Carry water and temperature between intervals |
| Maintenance | `Q10MaintenanceRespiration` | Organ mass and temperature, independently for each organ |

`HydraulicLeafEnergy` and `SteadyPlantHydraulics` stay on the CPU.
They sum demand across leaves and publish the accepted energy state after
the plant water balance converges. A local unpublished trial cannot
perform those operations. Energy balance with prescribed water
conductance and `ConstantA`, `FvcbRaw` or `C4Raw` also uses the CPU.

Use `PlantSimEngine.GPU(strict=true)` to catch a declined batch when testing
a new combination. See [the two-leaf example](../simulation/several_objects_simulation.md).

In this coupling, `Monteith` owns the iteration. Its single
`run_batch!` method delegates to `PlantSimEngine.run_kernel_batch!`.
PlantSimEngine follows the dependencies selected for each leaf. During
the solve the ordinary `run!` methods share private state, so a change
in trial leaf temperature is immediately visible to photosynthesis.
Only the final outputs return to the scene.

When contributing another law to the package, work through these checks.

1. **Keep the equation in the scalar model.** Keep fields parametric
   like `g0::T` in `BandB{T}`. Each instance has a concrete type and the
   CPU can still work with richer numbers. Choose storage that can hold
   the result, including any uncertainty propagated from the inputs.
   Restrict the values accepted by the device method and prepare any
   conversions there. Inspect every helper called by
   `run!`, including `gs_coupling`. Keep logging, allocations of dynamic
   arrays and exceptions out of the device calculation.
2. **Separate parameters from inputs.** The package's optional
   KernelAbstractions extension converts supported parameter sets to
   `Float32` and reads external inputs at each step. For example, `Tuzet`
   needs the current `Ψₗ`, while `Medlyn` gets its inputs from the local
   calculation. `Fvcb` reads `aPPFD` from the leaf. `ConstantAGs` prescribes
   assimilation, so it needs no photon flux. Both still need the radiation
   used by `Monteith`.
3. **Check the call contract.** Each declared child runs at least once
   on the same leaf, with the same sampled weather and `publish=false`.
   Every child output must be included in the parent's outputs. Leave
   whole-plant reductions and changes to plant structure outside the solve.
4. **Compare against scalar results.** Exercise darkness, high light,
   water stress and per-leaf overrides. Check all Monteith outputs,
   the energy residual and the number of iterations. A finite result
   alone does not establish convergence. Check tolerances in the physical
   units of each variable, especially near zero.

The [input conversions](https://github.com/VEZY/PlantBiophysics.jl/blob/master/ext/leaf_inputs.jl)
and [device tests](https://github.com/VEZY/PlantBiophysics.jl/blob/master/test/gpu/runtests.jl)
show how the built-in laws are handled. These conversion functions are
internal to PlantBiophysics. In your own package, use PlantSimEngine's
batch interface for an independently scheduled model.
