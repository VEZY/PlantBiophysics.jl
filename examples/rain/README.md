# Where does the rain go?

Start Julia 1.12 or later in this directory with the local project active.
The project loads PlantBiophysics from the repository root.

```julia
using Pkg
Pkg.instantiate()
include("check.jl")
include("agroforestry.jl")
rows = AgroRain.convergence()
only(r for r in rows if r.shade && r.pixel_size == 0.001).hits[1]
```

The tests pass rain through overlapping plates and a coupled
`CompositeModel`. The agroforestry example measures **first contact** on
the [synthetic light scene](../agroforestry) before runoff. With a 1 mm
shower on 4 m² and a 1 mm pixel, the partition in litres is

| Scene | Cacao | Coffee | Shade tree | Gaps |
|---|---:|---:|---:|---:|
| 48 leaves | 0.2292 | 0.1431 | 0 | 3.6277 |
| 144 leaves | 0.0868 | 0.0554 | 1.3705 | 2.4873 |

These are geometric predictions. To follow the water on a non-transpiring
object, connect the deposit to [SurfaceEnergy](../../docs/src/models/rain_interception.md).
The simulations omit splash and capture of drips. A transpiring leaf
would need an energy balance combining transpiration and evaporation.

## Use the projection from a light simulation

After loading `agroforestry.jl`, simulate light on a repeating plot, then
give the same `LightSimulation` to `RainInterception`. The two models
share a 4 mm grid. This example uses a uniform optical model to illustrate
that a leaf transmitting some light can still catch every drop.

```julia
using ArchimedLight, PlantBiophysics

(; scene, leaves) = AgroRain.agro_geometry()
optics = models_for("*" => ("Leaf" => translucent(par=0.15, nir=0.7,
    transparency=0.2),))
options = LightOptions(turtle_sectors=46, pixel_size=0.004,
    toricity=true, cache_radiation=false)
light = LightSimulation(scene, optics; options)
sky = SkyState(180., 85., 400., 450., 0.75, 0.25)
run_light(light, sky; step_duration_seconds=3600.)

rain = RainInterception(light;
    object_id=(id, node) -> node.source_owner.source_instance_id)
result = AgroRain.partition(rain, leaves; mm=1.)
(result.cacao, result.coffee, result.overstory, result.direct)
```

With ArchimedLight's `zenith_areas` API, the simulation retains first
contact at the zenith even with the radiation cache off. ArchimedLight
0.5.0 uses a separate vertical projection for this example. See the
[rain guide](../../docs/src/models/rain_interception.md) for grid
compatibility and how to refresh the model after growth.

## Canopy gauges and fruit temperatures

```julia
include("evaluation.jl")
rain = RainEvaluation.rainfall()
control = RainEvaluation.rainfall(gb=0.0)
fruit = RainEvaluation.orchard()
```

Sources, reuse terms and extraction details are in the
[fixture notes](../../test/inputs/evaluation/README.md).

**Rain.** [Li and Tian (2025)](https://doi.org/10.1029/2024WR038296)
placed three *Radermachera sinica* under simulated rain. For each
15-minute event, compare cumulative rain minus direct throughfall and
drainage against measured net interception. Check that the prediction
equals the increase in water storage plus cumulative net evaporation.
The cover (0.70) and area per ground area (2.384) describe a single
effective canopy. This experiment cannot test the 3D projection.
Use reported air temperature (14 °C) and RH (80%), assume zero shortwave,
thermal surroundings at air temperature and heat conductance 0.01 m/s.

Fitting just the final value at 40 mm/h gives capacity 0.4723 kg/m²
of surface. The other four events have a pooled RMSE of 0.237 mm
(120 samples after time zero, correlated within events). With no
boundary exchange and a refitted capacity the RMSE is 0.242 mm.
The uniform film gives the same final 1.152 mm for all five events.
Observed endpoints increase from 0.830 to 1.267 mm. The fit does not
reproduce the intensity dependence.

**Fruit.** Compare 144 [Gala apple readings](https://doi.org/10.5281/zenodo.10792723)
against two dry equilibrium cases. Assume infrared surroundings at air
temperature. Use the measured diameter and station wind with
[spherical convection, equations 5–6b](https://doi.org/10.1007/s10341-021-00544-y),
albedo 0.55 and emissivity 0.95. In shade the result equals air temperature.
For an illustrative overhead beam, divide absorbed global radiation by
four to spread it over a sphere. The corresponding RMSEs are 5.11 and
5.88 °C. With the alternative air channel they are 4.58 and 4.63 °C.
Only three weather records are available. The measured face, individual
exposure, local wind and thermal environment remain uncertain. The assumed
illumination does not improve on the air-temperature baseline.

## A continuously wet surface

The following optional comparison downloads three small CSVs from the
[pinned experiment](https://doi.org/10.5281/zenodo.241217) and verifies
their SHA-256 hashes. Pass an existing directory to reuse local files.

```julia
include("wet_paper.jl")
paper = mktempdir(WetPaper.evaluate)
```

[Schymanski, Breitenstein and Or (2017)](https://doi.org/10.5194/hess-21-3377-2017)
used 30 mm square paper with one wet face. Use dark plateaus 9–14 of
8a and all nine of 8b. In 9a exclude both records sharing a timestamp
with conflicting wind speeds. Use the corrected inlet dew point and
solve chamber humidity from **predicted** evaporation. Heat exchange
occurs on both faces. Halve the vapour conductance for the wet fraction
and report twice the simulated flux for comparison per wet face.
The laminar Nusselt term uses the smaller of Re and 3000.

| Series | n | Temperature RMSE, embedded | Temperature RMSE, IR | Latent heat RMSE |
|---|---:|---:|---:|---:|
| Dark | 15 | 0.90 °C | 0.49 °C | 26.49 W/m² |
| Illuminated | 10 | 0.94 °C | 0.89 °C | 56.41 W/m² |

No parameters were fitted to these observations. The dark bias against
the embedded probe is −0.88 °C. The light series uses the absolute
above-leaf radiometer signal as an estimate of absorbed light.
These steady observations leave drying time and storage capacity untested.
