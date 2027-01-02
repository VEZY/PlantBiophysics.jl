# Stomatal opening and closing

How much can a leaf open its stomata during a one-minute sunfleck?
Use [`StomatalDynamics`](@ref) to follow the response to a prescribed or
simulated target `Gₛ`. Each leaf retains its own conductance between intervals.

## A step change in the target

Here the initial conductance is 0.02 and the target is 0.22, both in
mol CO₂ m⁻² s⁻¹. The time constants are illustrative.

```@example stomatal_lag
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

kinetics = StomatalDynamics(opening_s=300, closing_s=600, initial_gs=0.02)
leaf = CompositeModel(kinetics;
    status=Status(Gₛ=0.22),
    environment=(duration=Minute(1),),
)
run!(leaf)
only(model_objects(leaf)).status.Gₛ_dynamic
```

In the first minute the stomata cover about 18% of the distance to the
target. In five minutes they would cover about 63% if the target stayed
constant.

## From shade to sun and back

Let [`Monteith`](@ref) publish a target calculated with [`Medlyn`](@ref).
Run the response model once per weather interval, after the energy solve.
Select the final conductance published by `energy_balance` explicitly because
the nested photosynthesis and stomatal models also declare `Gₛ`.
Compare the two conductances at the end of each minute.

```@example stomatal_lag
weather = Weather([
    Atmosphere(T=25.0, Wind=1.0, Rh=0.6, P=101.3,
        Ri_PAR_f=par, Ri_NIR_f=par, duration=Minute(1))
    for par in (10.0, 300.0, 10.0)
])
on = One(id=:leaf)
target_gs = One(within=Self(), application=:energy_balance, var=:Gₛ, policy=HoldLast())
scene = CompositeModel(
    Object(:leaf; scale=:Leaf, status=Status(sky_fraction=1.0, d=0.03));
    applications=(
        ModelSpec(ConstantAbsorption(0.8, 0.2); on),
        ModelSpec(Monteith(maxiter=50); on, name=:energy_balance),
        ModelSpec(Fvcb(); on), ModelSpec(Medlyn(0.01, 5.5); on),
        ModelSpec(kinetics; on, inputs=(Gₛ=target_gs,)),
    ), environment=weather,
)
sim = run!(scene; steps=3, outputs=:all)
samples = collect_outputs(sim; sink=nothing)
at(t, v) = only(r.value for r in samples if r.timestep == t && r.variable == v)
[(minute=t, target=at(t, :Gₛ), response=at(t, :Gₛ_dynamic)) for t in 1:3]
```

The target rises in sunlight and falls again in shade. The response lags
behind both changes. The model also returns `Gₛw_dynamic`, the stomatal
conductance to water vapour in mol H₂O m⁻² s⁻¹. This excludes cuticular loss
and boundary-layer transport.

!!! note "One-way coupling"
    The energy and carbon balances above use steady-state conductance.
    The lagged values let you study the conductance response separately.
    They do not change the simulated transpiration, temperature or assimilation.
    Keep this process on the weather clock and outside iterative model calls.

## Time integration

Following the first-order response in [Liu et al. (2024), Eq. 3](https://doi.org/10.5194/bg-21-1501-2024),
the model uses separate time constants for opening and closing. The paper
describes water conductance. With a fixed water-to-CO₂ diffusivity ratio,
both gases have the same relaxation time. For a fixed target over an interval,
the exact solution is

```math
g(t + \Delta t) = g_{\mathrm{target}}
+ \left[g(t)-g_{\mathrm{target}}\right] e^{-\Delta t/\tau}.
```

Use `opening_s` when the target exceeds the current conductance and
`closing_s` when it falls below it. The model reads the interval from
`environment.duration`. A long interval can hide a short sunfleck, so
choose forcing data that resolve the light changes of interest. Both dynamic
outputs describe the end of the interval. Integrating a flux over that
interval requires a separate calculation.

The [GPU executor](../simulation/several_objects_simulation.md#Run-the-same-leaves-on-a-GPU)
advances the conductance separately for each leaf. Schedule this application
after the model that supplies the target `Gₛ`. Updating it inside Monteith's
temperature loop would advance time more than once per weather interval.
