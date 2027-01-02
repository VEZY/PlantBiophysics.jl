# Cacao and coffee under a shade tree

How much light does a cacao leaf lose under a shade tree, and how much
does its CO₂ uptake change? Select **Focus on crops** and choose a leaf.
Switch between **With shade tree** and **Open sky**, then try
**Photosynthesis** and **Temperature**. The colours use the same scale
in both scenes.

```@raw html
<div class="pb-canopy">
  <iframe title="Compare cacao and coffee leaves with and without a shade tree" src="assets/agroforestry/index.html" loading="lazy" sandbox="allow-scripts"></iframe>
  <a href="assets/agroforestry/index.html" target="_blank" rel="noopener">Open the interactive canopy in a new tab ↗</a>
</div>
```

**Focus on crops** hides the upper crown while keeping its shadow.
**Open sky** shows a second simulation with the tree removed. Both use
the same 24 cacao and 24 coffee leaves. You can rotate the scene without
changing the sun position.

## What changes under the tree?

Across the two crops, adding the tree reduces absorbed light by **42.7%**
and net CO₂ assimilation by **18.6%**. The leaves cool by **1.72 °C** on
average. Compare two cacao leaves to see how much the response varies.

| Cacao leaf | Light in open sky | Light with tree | CO₂ uptake in open sky | CO₂ uptake with tree |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1,536 | 810 | 16.03 | 14.59 |
| 7 | 1,249 | 280 | 16.09 | 8.53 |

Light is absorbed photon flux density in µmol photons m⁻² s⁻¹. Net CO₂
uptake is in µmol CO₂ m⁻² s⁻¹. Under the tree, leaf 1 still receives enough
light to maintain most of its CO₂ uptake. Leaf 7 loses almost half.

The crop means weight each leaf by its area and exclude the 96 leaves of
the shade tree. The figure reads two stored CPU simulations of one hour
with the sun at 85° elevation. Air temperature is 27 °C, relative humidity
70% and wind speed 1.5 m s⁻¹. The crowns and parameters are synthetic.
A single noon comparison cannot predict seasonal yields.

## Run both scenes in Julia

In a checkout of [PlantBiophysics.jl](https://github.com/VEZY/PlantBiophysics.jl),
start Julia 1.12 or later in `examples/agroforestry`. The example project
loads PlantBiophysics from that checkout and uses ArchimedLight 0.4
(from 0.4.1). To simulate [rain interception](../models/rain_interception.md)
on these crowns, use the separate rain example with ArchimedLight 0.5.

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
include("stand.jl")

shaded = simulate_stand()
open_sky = simulate_stand(shade=false)
shaded.summary
open_sky.summary
```

Match leaves by ID to look at the same polygon in both simulations.

```julia
leaf_id = 7
for result in (open_sky, shaded)
    leaf = final_state(result.sim, leaf_id)
    @show leaf.aPPFD leaf.A leaf.Tₗ
end
```

In `stand.jl`, each species has a `CompositeModelTemplate`. The function
`plant` attaches its template to the leaves of an `ObjectInstance`.
One `CompositeModel` brings the plants and the scene's light model together.

- **At scene scale**, ArchimedLight computes interception and scattering
  once. A [light application](light_coupling.md) sends absorbed photon
  flux, shortwave radiation, sky fraction and area to each leaf by ID.
- **At leaf scale**, Monteith couples energy balance to photosynthesis
  and stomatal conductance. Cacao and coffee use `Fvcb` and `Medlyn` with
  different parameters. The shade tree uses `JohnsonBerry` with `Tuzet`
  and cuticular conductance at a prescribed water potential of −1 MPa.

To try a different combination, change `physiology` in `stand.jl`.
In a fresh session, run `include("export.jl")` and `export_stand()` from
the example directory to regenerate the interactive figure's data.

## Move leaf calculations to a GPU

Keep the same templates and choose the executor when you call `run!`.
Install the appropriate driver package in the example project first.
On Apple silicon, after loading `stand.jl`, run

```julia
import Metal
PlantSimEngine.available_devices()
plot = stand()
executor = PlantSimEngine.GPU(:Metal; strict=true)
simulation = run!(plot.model; executor)
summarize_stand(plot, simulation)
```

For NVIDIA hardware, use `import CUDA` and `:CUDA`. The CPU still computes
the light distribution. PlantSimEngine batches leaf calculations for
each species, with two batches in open sky and three under the tree.
The strict executor catches unsupported GPU execution. See
[GPU execution for several leaves](several_objects_simulation.md#Run-the-same-leaves-on-a-GPU)
for more on selecting a device.

## Where does the GPU help?

These measurements use an Apple M3 Max, Julia 1.13.3 with four threads,
PlantSimEngine 0.16.1, Metal.jl 1.13.0 and KernelAbstractions 0.10.9.
The default scalar CPU path uses Float64 and the GPU kernel uses Float32.
The tables show medians from 16 pairs after compilation warmup. Each pair
reverses the previous pair's execution order. The Mac also ran other work
during this experiment, so use these numbers as a guide for this machine.

### Construct and run the entire scene

Each sample includes the geometry, ArchimedLight on the CPU, preparation
of a new `CompositeModel`, and one call to `run!`. Only the leaf executor
changes between columns. The timer stops before validation and calculation
of the crown means.

| Scene | Leaves | CPU (ms) | Metal (ms) | CPU / Metal | GPU wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| Open sky | 48 | 202.060 | 204.244 | 0.99× | 6/16 |
| With tree | 144 | 1535.241 | 1565.473 | 0.98× | 6/16 |

For these two small scenes, use the CPU. Metal was faster in only 6 of
16 pairs in each scene. The GPU handles just the leaf models, so the cost
of building the canopy and solving light transport remains in both timings.

### Run many leaves with prescribed light

This second experiment isolates the cost of advancing a prepared simulation.
The canopy has interleaved cacao, coffee and shade leaves. All use `Fvcb`.
The crops use different Medlyn parameters and the shade leaves use
`ConstantGs`. A `ConstantAbsorption` model replaces the 3D light calculation.

Each sample advances four different hours with `continue!`. Times below
are per simulated hour, including transfers, synchronization and writing
leaf states. A ratio above one means the GPU was faster.

The first sustained GPU win in this sweep was at **1,536 leaves**.
At 768 leaves the CPU won every pair. At 1,536 leaves the GPU won all 16,
and at 24,576 leaves the ratio of medians reached **7.12×**.

The dots show each of the 16 paired measurements and the lines connect
the medians. Both axes are logarithmic. You can also download the
[paired timings](../assets/agroforestry/timings.csv) for both experiments.

```@example agroforestry
using PlantBiophysics, CSV, DataFrames, Statistics, CairoMakie

path = joinpath(pkgdir(PlantBiophysics), "docs", "src", "assets", "agroforestry", "timings.csv")
samples = CSV.read(path, DataFrame)
steps = filter(row -> row.scenario == "prescribed", samples)
times = combine(groupby(steps, :leaves),
    :cpu_ms => median => :cpu_ms, :gpu_ms => median => :gpu_ms)

ticks = times.leaves[1:2:end]
fig = Figure(size=(760, 350))
ax = Axis(fig[1, 1], xlabel="Leaves in the scene", ylabel="Time per simulated hour (ms)",
    xscale=log10, yscale=log10, xticks=(ticks, string.(ticks)))
for (key, device, colour) in ((:cpu_ms, "CPU", "#155e58"), (:gpu_ms, "Metal", "#ad451c"))
    scatter!(ax, steps.leaves, steps[!, key], color=(colour, 0.25), markersize=6)
    scatterlines!(ax, times.leaves, times[!, key], color=colour, label=device)
end
axislegend(ax, position=:lt)
fig
```

| Leaves | CPU (ms) | Metal (ms) | CPU / Metal | GPU wins |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 0.013 | 0.896 | 0.01× | 0/16 |
| 48 | 0.043 | 0.902 | 0.05× | 0/16 |
| 96 | 0.084 | 0.970 | 0.09× | 0/16 |
| 192 | 0.176 | 0.956 | 0.18× | 0/16 |
| 384 | 0.340 | 0.999 | 0.34× | 0/16 |
| 768 | 0.796 | 1.060 | 0.75× | 0/16 |
| 1,536 | 1.641 | 1.159 | 1.42× | 16/16 |
| 3,072 | 3.986 | 1.334 | 2.99× | 16/16 |
| 6,144 | 10.475 | 2.021 | 5.18× | 16/16 |
| 12,288 | 22.242 | 3.209 | 6.93× | 16/16 |
| 24,576 | 43.740 | 6.146 | 7.12× | 16/16 |

The first sustained win requires a faster GPU median and at least 12
wins in 16 pairs at that size and every larger size, with at least two
qualifying sizes. This count refers to the whole test canopy. The
crossover can change with the hardware, models and leaves in each batch.

### Repeat the benchmarks

In a fresh session with the example project active, run these scripts
from `examples/agroforestry` after installing the driver.

```julia
import Metal
include("../../benchmark/agroforestry.jl")
scenes = AgroforestryBenchmark.compare(:Metal)
include("../../benchmark/gpu_crossover.jl")
leaves = LeafCrossover.sweep(:Metal)
```

The checks run outside the timers. They verify the number of GPU batches,
convergence and energy closure and compare Monteith outputs against the
CPU. All 2,880 comparisons across the two 3D scenes passed the
numerical tolerances, including exact agreement on iteration counts.
