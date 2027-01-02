# Changelog

## Unreleased

## 0.20.0

### Migration

- Replace calls to the deprecated `Fvcb_net_assimiliation` with
  `Fvcb_net_assimilation`. The argument order and calculation are unchanged.
  The misspelled alias has been removed.

### Rain and surface energy

- Distribute vertical rain to the first exposed organs with `RainInterception`.
  This scene model runs on the CPU. Supply projected areas or compute them
  once per geometry with optional ArchimedLight 0.5. Couple the deposits to
  `SurfaceEnergy` in a `CompositeModel`. The [rain example](examples/rain/README.md)
  compares first contact on two canopies and describes measurement limits.
- Pass a `LightSimulation` to `RainInterception` to reuse its vertical
  first-contact areas when ArchimedLight provides `zenith_areas` and the
  grids match. Rebuild the rain model after changes to the scene.
- Use `SurfaceEnergy` for non-transpiring organs with a finite film of
  water, condensation, runoff and optional heat storage. A zero capacity
  gives a dry control. The model supports the optional GPU extension.

### Leaf models and evaluation

- Use `SteadyLeafEnergy` to solve leaf temperature with prescribed boundary
  and surface conductances and incident longwave radiation.
- The artificial-leaf comparison now uses absorbed shortwave radiation
  from the experiment and checks the enclosure balance separately from
  observations. The Monteith equations are unchanged.
- `C4Raw` and `C4` simulate C₄ photosynthesis with measured or calculated
  intercellular CO₂. The latter couples to Monteith and affine stomatal laws.
- `Buckley` evaluates stomatal conductance at supplied carbon inputs.
  `StomatalDynamics` tracks a lagged response to a target without feeding it
  back into the instantaneous leaf balance. `CAMCarbonBalance` tracks a
  malate pool with prescribed rates.
- The optional GPU executor supports `SurfaceEnergy`, `SteadyLeafEnergy`,
  `C4Raw`, `C4`, `Buckley`, `StomatalDynamics` and `CAMCarbonBalance`. `C4` can run
  inside Monteith with Medlyn, Tuzet or ConstantGs. With supplied carbon
  inputs, `Buckley` can drive `SteadyLeafEnergy` in a separate application.
- Fitting examples use CairoMakie. For equivalent Medlyn equations the
  conversion from CO₂ to water conductance scales the intercept and leaves
  the sensitivity parameter unchanged.

## 0.19.1

### Monteith leaf energy balance

- On CPU and GPU, `Monteith` now damps persistent oscillations in leaf
  temperature that can occur in light winds. It still tests the full
  temperature correction against `ΔT` before damping. The default tolerance
  (0.01 °C) and iteration limit (10) are unchanged.
- When `iter == maxiter`, the solver now reports the leaf temperature at
  which it evaluated the final fluxes. The energy balance did not converge.
  If earlier runs reached this limit, rerun those cases and check `iter`
  before interpreting the results. Leaf temperatures and fluxes can change.

### Agroforestry example

- Explore [cacao and coffee under a shade tree](examples/agroforestry/README.md)
  in an interactive figure. Reproduce the two scenes with ArchimedLight and
  compare CPU and GPU timings for the full scene and for larger leaf batches.

## 0.19.0

### Migration for custom stomatal models

Custom stomatal models must now declare both `Gₛ` (CO₂) and `Gₗw` (water)
and write both values on each call. The [model guide](docs/src/extending/implement_a_model.md)
shows how to implement the two conductance contracts. For an energy balance
without a stomatal model, supply the leaf water conductance explicitly.

### Model additions and fixes

- Add bounded `Evaluation.fit` methods for the Márquez and Johnson–Berry
  photosynthesis models using prescribed intercellular CO₂, leaf temperature
  and absorbed light. Fit TPU only when requested, and allow unsupported
  parameters to be fixed explicitly.

- Add `SteadyPlantHydraulics` and `HydraulicLeafEnergy` to balance whole-plant water supply with coupled leaf transpiration, including gravity and accepted-state publication. Soil potential and whole-plant conductance are explicit; no storage or soil model is implied.
- Add `Q10MaintenanceRespiration` with explicit organ dry biomass, living fraction and organ temperature. Outputs are positive carbohydrate-equivalent and CO2 release rates; it does not subtract leaf respiration a second time.
- Fix mixed-numeric-type constructors for Medlyn and Tuzet, and declare Tuzet's leaf water-potential contract for hydraulic coupling.

### Explicit conductance and concrete photosynthesis hypotheses

- Replace the conference `FvcbMechanisms` option matrix with concrete
  `FvcbMarquez`, `FvcbRectangularMarquez`, `JohnsonBerry` and
  `JohnsonBerryThermal` models. The stomatal law remains an interchangeable
  process. Numerical roots must satisfy biochemical and diffusion equations,
  including signed net exchange and stomatal floors.
- Add `CuticularConductance` for parallel cuticular water and CO₂ pathways.
  Its default pathway coefficient is a documented prior; stomatal intercepts
  remain stomatal CO₂ quantities. Use a transport-aware photosynthesis model
  to include cuticular CO₂ diffusion as well as water loss.
- Forward both conductances through the nested photosynthesis and Monteith
  trial calls and publish the accepted state.
- Document a conditional high-light-fit/lower-light test of the four hypotheses,
  separate from unchanged-coefficient coupled transfer. The rectangular response
  and Johnson–Berry are close on this dataset; no universal winner is claimed.

- Support PlantSimEngine 0.16 alongside 0.15 in simulations and benchmarks.
  The documentation also builds with PlantGeom 0.21.

### Optional device execution

- Add a KernelAbstractions extension for local light, photosynthesis,
  stomatal conductance, energy balance and organ respiration models. This
  requires PlantSimEngine 0.16.1 or later and an explicitly loaded GPU
  driver. PlantSimEngine 0.15 and 0.16.0 retain scalar execution.
- Monteith publishes chloroplast CO₂ (`C꜀`) from the accepted transport
  state. Its `Gbc` is per face. The iterative photosynthesis trial uses
  the current conductance across all exchanging faces, including the first
  iteration.
- Correct the compensation limit and dark response at low CO₂ in
  `FvcbRaw` and `FvcbIter`. Test relative convergence using the magnitude
  of assimilation when the net flux is negative.

## 0.18.1

### Fixed

- `Fvcb` now solves signed net assimilation, stomatal conductance, and CO₂
  diffusion consistently at zero, low, and high light. Zero-light net
  assimilation remains `A = -Rd`, preserving nighttime respiration. Negative
  `A` can produce `Cᵢ > Cₛ`; low-light photosynthesis is retained before
  subtracting respiration. Medlyn and Tuzet
  conductance floors are included as analytical solution branches. Prescribed
  `ConstantGs` conductance no longer depends on division by assimilation.

### Added

- `gs_coupling` exposes the affine conductance relation used by the analytical
  `Fvcb` solver. Custom conductance models can declare their intercept, slope,
  and floor explicitly; a nonlinear dependence on assimilation requires a
  different coupled solution.

## 0.18.0

This release adopts PlantSimEngine 0.15's `CompositeModel` API and makes radiation
units and reference areas explicit when coupling light interception and leaf
physiology. It requires PlantMeteo 0.9 and Julia 1.10 or later.

### Breaking changes

- Simulation examples and model kernels now use the PlantSimEngine 0.15 API.
  Replace `ModelMapping` with `CompositeModel(model...; status=Status(...),
  environment=...)` for a single object. Use `Object`, `ModelSpec`, and selectors
  for simulations with several objects or explicit coupling. Run the configured
  model with `run!(scene)` and export results with
  `collect_outputs(simulation; sink=DataFrame)`.
- Custom model kernels now receive `(model, status, environment, constants,
  context)` instead of a bundle of models. Required state inputs are declared
  with `PlantSimEngine.Required`, and meteorological inputs with
  `environment_inputs_`.
- Coupled Monteith, FvCB, FvCBIter, and ConstantAGs models must run in a compiled
  `CompositeModel`. They execute their declared dependencies through
  `run_call!`; targets are selected within the same object using `Self()`,
  without requiring the object to be named or scaled `Leaf`.
- Parameter fitting is now available through `PlantSimEngine.Evaluation.fit`.
  Import `PlantSimEngine.Evaluation` and use `Evaluation.fit(ModelType, data;
  options...)`. Evaluation statistics such as `RMSE`, `EF`, and `dr` also use
  this namespace.
- `Beer` and `BeerShortwave` now keep their canopy radiation outputs as current
  per-second rates. Temporal totals are no longer selected implicitly through
  `output_policy`; request `Integrate(...)` explicitly in an `OutputRequest`
  when exporting totals. Model-to-model bindings remain rate-valued; a model
  that consumes a total needs a separate, explicitly contracted adapter.
- Radiation normalization is now checked during model compilation. Beer
  outputs are per ground area, while FvCB and Monteith inputs use the
  `:surface_area` basis. Use `GroundToMeanLeafPPFD` or
  `GroundToMeanLeafShortwave` at the canopy boundary. Geometry-resolved
  ArchimedLight outputs use the same represented mesh surface as physiology
  and couple directly, without a separate leaf-area correction. The component
  diagnostics `Ra_PAR_f` and `Ra_NIR_f` remain uncontracted so neither can be
  renamed into the canonical PAR+NIR shortwave input.
- Removed the historical ARCHIMED YAML `read_model` parser and its parser-only
  helper API. Construct physiology models explicitly; use
  `ArchimedLight.read_models` for ARCHIMED optical model files.
- Removed the unimplemented `Translucent` MTG-array copier, the no-op
  `LightIgnore` model, and PlantBiophysics' conflicting `OpticalProperties`
  types. Couple a light producer with `outputs_to`, or omit light interception.

### Added

- `ConstantAbsorption` computes absorbed PAR, NIR, total shortwave radiation,
  and `aPPFD` from prescribed PAR and NIR absorption fractions. Incident and
  absorbed radiation use the same represented surface area. This model is
  useful for prescribed light conditions, such as a measurement chamber; it
  does not simulate canopy shading.
- `GroundToMeanLeafPPFD` and `GroundToMeanLeafShortwave` convert canopy radiation
  per ground area to mean radiation per leaf area using LAI.
- Regression tests based on the published global evaluation, daily evaluation,
  and Schymanski leaf energy-balance cases.

### Fixed

- Beer extinction fitting now inverts the absorbed fraction with
  `k = -log1p(-f_abs) / LAI`, where
  `f_abs = aPPFD / (Ri_PAR_f * J_to_umol)`. It rejects empty data and invalid
  observations, including non-positive incident radiation or LAI and absorbed
  fractions outside `[0, 1)`.
- Tuzet now declares assimilation `A` as a required input, allowing
  PlantSimEngine to validate it and infer its dependency on an assimilation
  producer.

### Changed

- Package and test environments use registered PlantSimEngine 0.15 dependencies.
  The core test suite no longer installs or tests ArchimedLight; geometry-based
  light coupling is documented as an optional integration.
- Added compatibility with CSV 1.0 and OrderedCollections 2.0.
- `BeerShortwave(k)` retains its historical `k_NIR = 0.48` default.

### Documentation

- Rebuilt the documentation with Bonito, a new landing page, static figures,
  and examples for fitting parameters and simulating daily oil-palm assimilation.
- Updated tutorials to use `CompositeModel` directly and explain required
  inputs, output collection, uncertainty propagation, simulations with several
  objects, multiple simulation rates, and coupling light with physiology.
- Added static-export checks and documentation builds for pull requests.

### Deprecations

- Use `Fvcb_net_assimilation`; the misspelled
  `Fvcb_net_assimiliation` compatibility wrapper will be removed in v0.20.
