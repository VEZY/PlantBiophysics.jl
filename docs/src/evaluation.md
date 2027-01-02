# Model evaluation

This page compares simulated assimilation, transpiration, stomatal
conductance, leaf temperature, and energy fluxes with measurements. For
comparisons with other models, see the [paper](https://academic.oup.com/insilicoplants/article/7/2/diaf021/8285686) and its
[companion website](https://vezy.github.io/PlantBiophysics-paper/).

## How to read the figures

In an observed-versus-simulated plot, points close to the 1:1 line indicate
agreement. Each panel reports two measures:

- **NRMSE** is the root mean squared error divided by the observed range.
  Smaller values indicate less error.
- **EF** is modelling efficiency. A value of 1 indicates perfect agreement;
  0 is equivalent to always predicting the mean observation, and negative
  values indicate a poorer prediction than that mean.

The descriptions below identify which quantities are simulated and which
are supplied from measurements. This matters when interpreting a model's
performance, especially when stomatal conductance is prescribed.

## Global evaluation

![Observed and simulated A, E, Gs, and Tl for PlantBiophysics](assets/evaluation/medlyn_global.svg)

The coupled FvCB--Medlyn--Monteith simulation is evaluated against the
Tumbarumba gas-exchange measurements from
[Medlyn, Pepper, and Keith (2015)](https://doi.org/10.6084/m9.figshare.1538079.v1).
The paper's `Ca > 150 ppm` quality filter leaves 536 observations. Each
observation is evaluated once; this avoids the duplicated timestamp matches in
the historical paper workflow. The grey line is the 1:1 relationship.

## Daily evaluation

![Daily observations, PlantBiophysics simulations, and propagated uncertainty](assets/evaluation/medlyn_daily.svg)

This six-observation sequence is for tree 3 on 14 November 2001 in the same
Tumbarumba dataset. The line is the mean of 2,000 uncertainty-propagation
particles, and the shaded ribbon spans their 2.5th to 97.5th percentiles.

Measured stomatal conductance is forced in this scenario because these spot
measurements do not provide the response curve needed to fit a stomatal model.
The figure therefore evaluates the photosynthesis and energy-balance response
conditional on measured conductance; it is not an independent validation of
stomatal conductance.

## [Schymanski and Or (2017)](@id schymanski-evaluation)

How does wind change the cooling of an artificial leaf? In
[Schymanski and Or (2017), figure 6a](https://hess.copernicus.org/articles/21/685/2017/hess-21-685-2017.pdf#page=9),
the perforated foil has a prescribed water vapour conductance of 0.042 m/s.
All 14 observations have zero absorbed shortwave radiation (`R_s`). This
experiment tests heat and water exchange with a fixed conductance.

![Heat fluxes and net radiation versus wind speed in the artificial leaf experiment](assets/evaluation/schymanski_energy_fluxes.svg)

The left panel compares simulated sensible heat (`H`) and latent heat
(`λE`) with measurements. The right panel separates three estimates of
net radiation (`Rn`) from the measured sum of heat fluxes (stars).

- Circles show observations. The measured `Rn_leaf` averages 12.45 W/m².
- The dashed line shows the authors' numerical solution (`R_s − R_ll`),
  which averages 36.98 W/m² with a wall temperature of 295.15 K.
- Solid lines show PlantBiophysics. Following
  [equation 2](https://hess.copernicus.org/articles/21/685/2017/hess-21-685-2017.pdf#page=2),
  both faces exchange infrared radiation with an ideal enclosure. We set
  the emissivities to 1 and `sky_fraction=2.0` to represent both faces.
  `Monteith` approximates wall temperature by air temperature, which varies
  from 295.00 to 296.53 K. Its mean `Rn` is about 40 W/m².

The measured `H + λE − Rn` averages **+58.58 W/m²**. The authors discuss
[limitations of the radiation sensors](https://hess.copernicus.org/articles/21/3377/2017/hess-21-3377-2017.pdf#page=8).
We preserve this discrepancy in the observations and check energy closure
separately in the simulations.

!!! note "Change from the 0.19.1 evaluation"
    The earlier scenario supplied measured net radiation as shortwave
    input, then calculated infrared exchange again. Using `R_s` and the
    enclosure changes the evaluation figure and regression values.
    The `Monteith` equations are unchanged.

The source data come from the
[`Schymanski_leaf-scale_2016`](https://github.com/schymans/Schymanski_leaf-scale_2016)
repository.

To reproduce just this figure, run the
[standalone Schymanski wrapper](models/schymanski.jl) from the repository root.

```bash
julia --project=docs docs/src/models/schymanski.jl
```

The wrapper calls the same scenario as the numerical regression tests and the
same plotting code as the complete documentation build.

## Reproducing the figures

The SVG files are regenerated at the start of every Documenter build.
Generation uses only the committed offline test fixtures. To regenerate the
figures without building the rest of the documentation, instantiate the
`docs` environment and run:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/figures/generate_evaluation_figures.jl
```

The figures and numerical regression tests share the same scenarios, inputs,
parameters, filters, and unit conversions. The tests compare NRMSE, RMSE,
bias, normalized bias, and EF with the paper repository's reference results
for Medlyn and the enclosure scenario above for Schymanski and Or.
Their tolerances allow small numerical differences while detecting a
meaningful loss of model performance.

The Medlyn fixtures are distributed under CC BY 4.0. Their file identifiers,
checksums, extraction history, and the provenance note for the Schymanski data
are recorded in `test/inputs/evaluation/README.md`.
