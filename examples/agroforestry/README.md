# How does an overstory change leaf energy balance?

Compare the same 24 cacao leaves and 24 coffee leaves at noon with and
without a 96-leaf shade tree. The sky, weather and crop geometry stay fixed.
The synthetic crowns and parameters illustrate model coupling. They have
no field calibration.

## Run on a CPU

Use Julia 1.12 or later. Open a Kaimon session with this directory as its
project and working directory. Instantiate once, then run either scenario.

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

The example uses PlantBiophysics 0.19 and PlantSimEngine 0.16.1. The
project pins [ArchimedLight #75](https://github.com/VEZY/ArchimedLight.jl/pull/75)
because the registered ArchimedLight 0.4.0 does not allow PlantSimEngine
0.16. Only this project needs the pin.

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
This small scene illustrates coupling. Use the [separate benchmark](../../benchmark/README.md#find-the-gpu-crossover-for-a-mixed-canopy)
to measure warm leaf performance with imposed light.

## Check the results

In a fresh session in this directory, load the check script, which includes
`stand.jl`. Call `check_stand()` for CPU only, or use an installed driver.

```julia
import Metal
include("check.jl")
results = check_stand(driver=:Metal)
results.differences
```

The checks cover the leaf areas, stable crop geometry, convergence, energy
closure and the number of GPU batches. Each template has its own energy
application, giving three batches with the shade tree and two without it.
The comparison lists every field outside the portable GPU test tolerances,
including differences in iteration count. Use
`@assert all(isempty, results.differences)` if exact iteration counts and
agreement at those tolerances are required.

On an M3 with PlantBiophysics 0.19.0, leaf 127 of the shade tree took
64 iterations on CPU and 82 on Metal. Both passed the default temperature
stopping criterion of 0.01 °C. Six fields differed at the portable test
tolerances, including sensible heat by 0.066 W/m². All crop leaves passed
those comparisons in both scenarios. Tightening the temperature criterion
to 0.001 °C caused that shade leaf to reach the iteration limit on both
executors. Check convergence before using different forcing or tolerances.
