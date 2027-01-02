# How does an overstory change leaf energy balance?

Compare the same 24 cacao leaves and 24 coffee leaves at noon with and
without a 96-leaf shade tree. The sky, weather and crop geometry stay fixed.
The synthetic crowns and parameters illustrate model coupling. They have
no field calibration.

## Run on a CPU

Use Julia 1.12 or later with this directory as the active project and
working directory. Instantiate once, then run both scenarios.

```julia
using Pkg
Pkg.instantiate()
include("stand.jl")
shaded = simulate_stand()
open_sky = simulate_stand(shade=false)
shaded.summary
open_sky.summary
final_state(shaded.sim, 1)
```

The example loads PlantBiophysics from the repository root via
`[sources]` in [Project.toml](Project.toml). Keep the example inside the
checkout so it uses the same Monteith implementation as the package tests.
Check `pkgdir(PlantBiophysics)` if you previously ran the example against a
registered release.

The light example uses ArchimedLight 0.4 (from 0.4.1) and PlantSimEngine
0.16 (from 0.16.1). To project rain on the same crowns, switch to the
[rain example](../rain), which uses ArchimedLight 0.5. Both projects keep
the geometry dependencies optional for PlantBiophysics users.

## Explore the two simulations

Open the [interactive figure](../../docs/src/assets/agroforestry/index.html)
locally in a browser. Keep its three companion files in the same directory.
Switch between the two simulations while following a single crop leaf.
The viewer runs offline using the checked CPU results.

After changing a model, the weather or a crown, regenerate the data
in a fresh Julia session from this directory.

```julia
include("export.jl")
export_stand()
```

This runs both simulations and checks convergence, energy closure and crop
geometry before writing `docs/src/assets/agroforestry/data.js`.

## What runs where

[The scene](light.jl) consists of twelve-sided leaf polygons in metres.
The finite domain has no ground, stem surfaces or periodic copies. With
a 4 mm pixel size, 46 sky sectors and scattering, one ArchimedLight
application computes light for the entire scene on the CPU. Stable IDs
associate each polygon with one leaf. The application distributes absorbed
photon flux, absorbed shortwave radiation, sky fraction and area.

[The plant templates](stand.jl) run in that same `CompositeModel`. Each
species uses Monteith with up to 100 iterations. Cacao and coffee use
Fvcb and Medlyn with different parameters. The shade tree uses JohnsonBerry,
Tuzet and cuticular conductance at a prescribed leaf water potential of
−1 MPa. Edit `physiology` to change those choices. There is no separate
physiology loop or manual copying of light values.

The forcing is one synthetic hour with air temperature 27 °C, 70% relative
humidity, wind 1.5 m/s, 400 W/m² PAR and 450 W/m² near-infrared. The direct
fraction is 0.75. Absorbed PAR is converted with 4.57 µmol photons/J.

Each row reports one crown. The means of `aPPFD` (µmol photons/m²/s),
`A` (µmol CO₂/m²/s) and `Tₗ` (°C) are weighted by leaf area.
`net_CO₂` (µmol CO₂/s) sums assimilation over that crown's leaf area.
Compare only the two crop rows between scenarios.

## Run the leaf models on a GPU

Install your driver in the example project. In a session with Metal installed,
keep the scene and templates unchanged and select the executor in `run!`.

```julia
import Metal
PlantSimEngine.available_devices()
plot = stand()
gpu = run!(plot.model; executor=PlantSimEngine.GPU(:Metal; strict=true))
summarize_stand(plot, gpu)
```

With NVIDIA hardware, import CUDA and select `:CUDA`. The driver is optional.
[Time the complete scene](../../benchmark/README.md#time-the-complete-agroforestry-scene)
to include the light calculation. Use the [leaf benchmark](../../benchmark/README.md#find-the-gpu-crossover-for-a-mixed-canopy)
to measure warm leaf performance with prescribed light at larger sizes.

## Check the results

In a fresh session in this directory, load the check script, which includes
`stand.jl`. Call `check_stand()` for CPU only, or use an installed driver.

```julia
import Metal
include("check.jl")
results = check_stand(driver=:Metal)
@assert all(isempty, results.differences)
```

The checks cover the leaf areas, stable crop geometry, convergence, energy
closure and the number of GPU batches. Each template has its own energy
application, giving three batches with the shade tree and two without it.
The GPU executor uses `strict=true` to prevent silent fallback to the CPU.
The assertion above separately checks numerical agreement. Inspect
`results.differences` for the leaf ID, field and both values of any mismatch.

With the Monteith correction in this checkout, all 2,880 comparisons on
an Apple M3 Max passed at the portable GPU test tolerances, including the
iteration counts. This covers 15 outputs per leaf across 144 leaves with the
shade tree and 48 without it, at the default temperature tolerance of 0.01 °C.

For a stricter check, set `ΔT=0.001` in `stand_energy()` in
[stand.jl](stand.jl). At that tolerance, leaf 127 of the shade tree previously
exhausted all 100 trials. It now converges on trial 8 on both CPU and Metal
(`iter == 7` counts the rejected trials). Check convergence again when
changing the weather or models.

With `ΔT=0.001`, both devices still meet the stopping criterion on every
leaf. One leaf in the upper crown (132) stops one trial earlier on Metal.
The remaining temperature corrections are −0.000326 °C on CPU and
+0.000998 °C on Metal. The two accepted temperatures differ by 0.001002 °C.
At this tighter setting, `check_stand` reports four differences on leaf 132
(`Tₗ`, `Ra_LW_f`, `H` and `iter`), so the parity assertion above fails.
The temperature stopping rule limits the next correction in each solve.
It cannot guarantee identical iteration counts across floating-point types.
