# PlantBiophysics

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://VEZY.github.io/PlantBiophysics.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://VEZY.github.io/PlantBiophysics.jl/dev)
[![Build Status](https://github.com/VEZY/PlantBiophysics.jl/workflows/CI/badge.svg)](https://github.com/VEZY/PlantBiophysics.jl/actions)

PlantBiophysics provides reusable Julia models for leaf light interception,
photosynthesis, stomatal conductance, and energy balance. Models implement the
PlantSimEngine kernel contract and can be assembled on one leaf or inside
larger multi-plant scenes.

## Installation

```julia
using Pkg
Pkg.add("PlantBiophysics")
```

## One-leaf simulation

```julia
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

meteo = Atmosphere(
    T=22.0,
    Wind=0.8333,
    P=101.325,
    Rh=0.45,
    duration=Hour(1),
)

scene = CompositeModel(
    Monteith(),
    Fvcb(),
    Medlyn(0.03, 12.0);
    status=Status(
        Ra_SW_f=13.747,
        sky_fraction=1.0,
        aPPFD=1500.0,
        d=0.03,
    ),
    environment=meteo,
)

simulation = run!(scene)
leaf = only(model_objects(scene))
(temperature=leaf.status.Tₗ, assimilation=leaf.status.A)
```

`CompositeModel` combines these models on one object representing the leaf.
For simulations with several objects, use `Object`, `ModelSpec`, and selectors
such as `One` and `Many` to describe which models apply and how they exchange
values.

PlantBiophysics models preserve generic numeric types, which supports units,
automatic differentiation, and uncertainty propagation when the supplied
operations support those types. Model parameter types do not implicitly change
runtime status carriers: use `type_promotion` for a general mapping or
`status_transform` for variable-specific conversion.

## Run leaf models on a GPU

With PlantSimEngine 0.16.1 or later, install and import your GPU driver in
the simulation project. Keep the same model declarations and pass
`executor=PlantSimEngine.GPU()` to `run!`. The [two-leaf example](docs/src/simulation/several_objects_simulation.md)
shows how to change the photosynthesis model and check the selected device.
The GPU driver and KernelAbstractions remain optional for CPU simulations.

The [agroforestry example](examples/agroforestry/README.md) compares cacao and
coffee with and without a shade tree. One ArchimedLight application supplies
light to all leaves in the scene. The plant templates select photosynthesis
and stomatal conductance separately for each species.
[Explore the interactive canopy and compare CPU and GPU timings](https://vezy.github.io/PlantBiophysics.jl/dev/simulation/agroforestry.html)
or [run the benchmarks locally](benchmark/README.md#time-the-complete-agroforestry-scene).

## Development

PlantBiophysics supports PlantSimEngine 0.15 and 0.16.
From a checkout of this repository, install the dependencies and run the tests:

```julia-repl
pkg> activate .
pkg> instantiate
pkg> test
```

If an existing local environment uses a development checkout or a Git revision
of PlantSimEngine, return it to the registered release with:

```julia-repl
pkg> free PlantSimEngine
```

Build the documentation with the current Julia release. Its environment uses
this PlantBiophysics checkout and registered dependency releases:

```julia-repl
pkg> activate docs
pkg> instantiate
```

Then build it with `julia --project=docs docs/make.jl`.

Performance benchmarks use [AirspeedVelocity.jl](https://github.com/MilesCranmer/AirspeedVelocity.jl)
with either supported version of PlantSimEngine. See [benchmark/README.md](benchmark/README.md) for
local comparisons and automatic PR benchmark comments.

## Questions

Use the [issue tracker](https://github.com/VEZY/PlantBiophysics.jl/issues) or
the [Virtual Plant Lab forum](https://fspm.discourse.group/c/software/virtual-plant-lab).
