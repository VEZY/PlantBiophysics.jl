# Performance benchmarks

This suite adapts the coupled `Monteith`–`Fvcb`–`Medlyn` workload from
[the PlantBiophysics paper's performance script](https://github.com/VEZY/PlantBiophysics-paper/blob/main/notebooks/performance/Fig5_PlantBiophysics_performance_noPluto.jl)
to the `CompositeModel`, `Object`, and `ModelSpec` API of PlantSimEngine 0.15 and 0.16.
It uses deterministic synthetic daylight conditions and explicit physiological
parameters. It measures PlantBiophysics performance; it does not reproduce the
paper's comparisons against R or LeafGasExchange.

## Run the suite locally

In a Julia session started through Kaimon for the `benchmark` directory, first
develop this checkout and instantiate the benchmark environment:

```julia
using Pkg
Pkg.develop(PackageSpec(path=dirname(pwd())))
Pkg.instantiate()
include("benchmarks.jl")
results = run(SUITE)
```

`Pkg.develop` also makes this work on Julia 1.10, which does not use `[sources]`.
Timing results have no pass/fail threshold because they depend on the host.

## Compare revisions with AirspeedVelocity

Install the [AirspeedVelocity CLI](https://github.com/MilesCranmer/AirspeedVelocity.jl#installation)
in a separate tools environment. From this repository, compare the working
tree with a chosen compatible Git revision:

```sh
mkdir -p benchmark/results
benchpkg --path=. --rev=BASELINE,dirty --script=benchmark/benchmarks.jl --add=PlantMeteo@0.9,PlantSimEngine@0.15 --output-dir=benchmark/results --exeflags='--threads=1'
benchpkgtable --path=. --rev=BASELINE,dirty --input-dir=benchmark/results --mode=time,memory --ratio
```

Choose a `BASELINE` that supports the same engine version as the working tree.
The example pins PlantSimEngine 0.15 for comparisons with PlantBiophysics 0.18.1.
Use `PlantSimEngine@0.16` when both revisions support it.
`--script` freezes this checkout's suite for both revisions. It bypasses
automatic discovery of `benchmark/Project.toml`, so `--add` explicitly supplies
the weather and engine dependencies. After committing the suite, replace
`--script` and `--add` with `--bench-on=SUITE_COMMIT` to freeze both the suite
and its benchmark dependency specification at that commit. AirspeedVelocity
copies `Project.toml` and resolves dependencies for each revision. Check the
resolved versions before attributing a timing change to PlantBiophysics.
Use the same Julia version and thread count for comparisons. Do not tune
`evals`: mutating simulations require the suite's `evals=1`.

The **Benchmarks** workflow compares the base and head commits of each pull
request on Julia 1.10 with one thread. It uses the head revision's suite and
benchmark project for both runs. Check the resolved PlantSimEngine and
PlantMeteo versions in the job log when a dependency bound changes.

Open the workflow summary for time and memory comparisons. A base/head
ratio above one means the head used less time or memory. The JSON results
and Markdown report are available as a workflow artifact for seven days.

## What is measured

| Case | Leaves | Timesteps |
| --- | ---: | ---: |
| `1_leaf_1_step` | 1 | 1 |
| `1_leaf_1000_steps` | 1 | 1000 |
| `1000_leaves_1_step` | 1000 | 1 |
| `100_leaves_100_steps` | 100 | 100 |

Each case has three measurements:

- `construction`: build the objects, independent leaf statuses, and model applications.
- `run`: call `run!` on a fresh scene, including structural compilation, runtime preparation, and simulation.
- `execution`: call `continue!` on a fresh simulation prepared at step zero, excluding construction and runtime preparation.

Weather generation is excluded from every timing. All simulations explicitly
use `outputs=:none`, so output recording and table conversion are excluded.
Each sample gets fresh mutable state and performs exactly one evaluation.
Defaults are 20 samples with a one-second time budget per benchmark, after
Julia's compilation warmup. Reported times and allocations are per entire
case; divide by leaves × timesteps for a per-leaf, per-step value.

## Time the complete agroforestry scene

Use the [agroforestry project](../examples/agroforestry/README.md) as the
active project and working directory. Install the GPU driver for your
machine in that environment. In a fresh Julia session on Apple silicon, run

```julia
import Metal
include("../../benchmark/agroforestry.jl")
scenes = AgroforestryBenchmark.compare(:Metal)
scenes.shaded.cpu_samples_ms
scenes.shaded.gpu_samples_ms
```

For NVIDIA use `import CUDA` and `:CUDA`. The two executors use the same
geometry, weather, optical properties and species templates. The CPU
always computes the light distribution. The GPU executes the coupled
leaf models. The script first checks batch counts and numerical agreement.

Each timed call constructs a new scene and runs one hour, including
ArchimedLight, model preparation and publication of leaf states. Validation,
compilation warmup and calculation of crown means are outside the timer.
The result includes the medians, individual samples and GPU wins in 16
alternating pairs for 48 leaves in open sky and 144 with the shade tree.
Both benchmarks compare the default Float64 CPU computations with the
portable Float32 GPU kernels. Run on an idle machine when possible.

To measure only the leaf computations in the same environment, run

```julia
include("../../benchmark/gpu_crossover.jl")
results = LeafCrossover.sweep(:Metal)
```

## Find the GPU crossover for a mixed canopy

Use a separate Kaimon session and project with Julia 1.12 or later, PlantBiophysics
0.19 or 0.20, PlantMeteo 0.9, PlantSimEngine 0.16.1 or later in the 0.16
series and your GPU driver. Start in the
repository root. For example, on a machine with CUDA.jl installed, run

```julia
import CUDA
include("benchmark/gpu_crossover.jl")
results = LeafCrossover.sweep(:CUDA)
```

On Apple silicon import `Metal` instead and pass `:Metal`. For a quick check,
use `LeafCrossover.sweep(:Metal; sizes=(12, 3072), pairs=2)`. The driver is
optional and specific to the machine. The benchmark does not install it.

Each size has interleaved cacao, coffee and shade leaves. All use Monteith and
Fvcb. The crops have different Medlyn parameters and the shade tree uses
ConstantGs. Prescribed absorption removes the cost of light transport. See
[the geometry example](../examples/agroforestry/README.md) for a separate
experiment using ArchimedLight.

Each pair compares the default scalar `run!` path with strict GPU execution
over the same four hourly conditions, alternating which executor goes first.
The timer covers `continue!`, data transfers, synchronization and publication
of leaf states. It excludes setup, compilation warmup, counters and validation.
A separate instrumented cycle checks three GPU batches per hour. The final
cycle verifies convergence on both devices, compares every Monteith output
on every leaf against the CPU reference and checks absorbed light and
energy closure.

The CSV rows prefixed with `summary,` report median milliseconds per hour,
the ratio of medians, the number of GPU wins, counters and maximum errors.
A sustained win requires a faster GPU median and at least 75% of paired
cycles won at that size and every larger size, with at least two qualifying
sizes. The reported count applies to this scene and hardware. A batch-size
threshold in `Auto` counts compatible targets, which may be a subset of the
total leaf count.
