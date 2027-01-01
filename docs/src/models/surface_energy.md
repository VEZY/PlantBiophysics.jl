# Water films and organ temperature

A fruit can cool as rainwater evaporates from its surface, even when it
does not transpire. [`SurfaceEnergy`](@ref) keeps the intercepted water on
each object. Here a small deposit evaporates during the first five minutes.
There is no more water to evaporate in the second interval.

```@example film
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

air = Atmosphere(T=25.0, Wind=1.0, Rh=0.5, duration=Minute(5))
fruit = SurfaceEnergy(water_capacity=0.10, initial_water=0.002)
scene = CompositeModel(fruit;
    status=Status(Ra_SW_f=150.0, Ri_LW_f=420.0, Gbₕ=0.01),
    environment=Weather([air, air]),
)
sim = run!(scene; steps=2, outputs=:all)
rows = collect_outputs(sim; sink=nothing)
at(t, v) = only(r.value for r in rows if r.timestep == t && r.variable == v)
[(step=t, temperature=at(t, :organ_temperature_C),
  evaporation=at(t, :evaporation), water_left=at(t, :surface_water)) for t in 1:2]
```

The example values illustrate the model. All inputs refer to the same
**exposed surface area**. A water mass of 1 kg/m² corresponds to 1 mm of
liquid water spread uniformly over that area.

With the same radiation, conductance and air at 25 °C and 50% relative
humidity, changing the initial film gives these five-minute balances.
The capacity is 100 g/m² and heat storage is zero.

| Initial water (g/m²) | Evaporated (g/m²) | Remaining (g/m²) | Temperature (°C) |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 31.87 |
| 2 | 2 | 0 | 30.97 |
| 100 | 23.11 | 76.89 | 21.32 |

These are simulated temperatures for the interval. With 2 g/m² the
temperature returns to 31.87 °C in the next interval. With 100 g/m²
evaporation can continue into the next interval.

| Input | Meaning | Unit |
|:--|:--|:--|
| `Ra_SW_f` | Absorbed shortwave radiation | W/m² |
| `Ri_LW_f` | Incoming thermal radiation before absorption | W/m² |
| `Gbₕ` | Boundary-layer conductance for heat | m/s |
| `water_input` | Liquid delivered to this surface at the start of each interval, default 0 | kg/m² per step |

Use incoming infrared radiation from measurements or a radiation model.
For a black enclosure at 25 °C, use `black_body(25.0)`. Supply a conductance
appropriate to the geometry and flow around the organ. Wind speed alone
does not specify this conductance. For a small flat patch under forced
convection, [`gbₕ_forced`](@ref) gives one possible estimate.

## Dry, wet and continuously supplied surfaces

- Use `SurfaceEnergy(water_capacity=0.0)` to suppress phase changes entirely.
  Any deposit drains. This is a dry control.
- Set a positive capacity and supply `initial_water` for a single wetting
  event. An initially empty film can still collect dew.
- Supply `water_input` from an interception process to add water later.
  A constant status input is repeated **every** step. The example below
  replenishes a wetted surface at every interval. Check that the reserve
  stays positive if you want a continuously wet reference.

```@example film
wet = CompositeModel(
    SurfaceEnergy(water_capacity=0.10, heat_capacity=6000.0, initial_temperature=25.0),
    Q10MaintenanceRespiration(Q10=2.0, Mr=0.002, T_ref=25.0, P_alive=0.5);
    status=Status(Ra_SW_f=150.0, Ri_LW_f=420.0, Gbₕ=0.01,
                  water_input=0.10, structural_mass_gDM=1000.0),
    environment=air,
)
run!(wet)
s = only(model_objects(wet)).status
(T=s.organ_temperature_C, respiration=s.Rm_CO2_umol_s, water=s.surface_water,
 water_error=0.10 - s.runoff - s.evaporation - s.surface_water,
 energy_error=s.Rn - s.H - s.λE - s.heat_storage)
```

The [respiration model](maintenance_respiration.md) receives the organ
temperature directly. Here we approximate the surface and living tissue
by a single temperature. The capacities and respiration coefficients are
illustrative. A thick trunk may need a radial conduction model.

## How water and energy are conserved

The optional heat capacity per area `heat_capacity` (J m⁻² K⁻¹) gives the
surface a memory of the previous interval. A positive value requires
`initial_temperature` (°C). Zero gives a steady balance. Each weather
interval of length Δt seconds uses a single implicit temperature.

```math
R_{SW,abs} + ε(R_{LW,in} - σT_K^4)
= ρ c_p g_{bh}(T-T_a) + λ E + C_A (T-T_{old})/Δt .
```

Following [Schymanski and Or (2017), equations 4–6](https://doi.org/10.5194/hess-21-685-2017),
the wet surface exchanges water through the boundary layer. The flux
equals the boundary conductance for vapour times the difference in vapour
mass concentration between the saturated surface and the air. There is no
stomatal resistance in this path. Vapour loss comes entirely from the
water film. No photosynthesis or stomatal model is required.

The deposit fills the film up to capacity. The temperature solve limits
positive evaporation to the retained amount divided by Δt. Negative
evaporation adds condensate. Excess water from deposition and dew drains
as `runoff`. The amount `evaporation` equals EΔt. The available water
is held fixed during all trial evaluations and the stock is updated once
after convergence.

```math
W_{old} + I = W_{new} + E Δt + Q_{runoff}.
```

!!! note "Time and area"
    Schedule the model once per source weather interval. Liquid input is
    the intercepted amount per exposed surface area. Converting rainfall
    per ground area to each organ is the job of
    [RainInterception](rain_interception.md).
    The film is treated as uniform. The reported temperature represents
    the interval with the limited flux, so use shorter steps to resolve
    rapid drying. This formulation omits ice, phase changes of frozen water,
    heat carried by incoming drops and transpiration through the surface.

See [leaf energy balance](energy_balance.md) for a transpiring leaf.

## Many organs on one device

Apply the same model to many objects with `ModelSpec(model; on=Many(scale=:Fruit))`.
Each fruit keeps its own water content and temperature. For a scene called
`orchard`, import your device driver and use
`run!(orchard; executor=PlantSimEngine.GPU(; strict=true))` when all
applications support the GPU. The optional extension uses Float32 on the
device. Use the CPU for reference calculations or other numerical types.
