# Stomatal conductance from residual photosynthetic capacity

How strongly can a leaf open its stomata when photosynthesis is limited
by CO₂? [`Buckley`](@ref) uses the difference between the observed or
prescribed assimilation rate and the rate the leaf could sustain if CO₂
were saturating. Both rates must describe the same light and temperature.

## A prescribed carbon state

The parameters below illustrate the simplified formulation in
[Buckley, Lamour et al. (2026), Table 1 and Eq. 5](https://doi.org/10.1111/gcb.70999).
Supply the two assimilation rates in µmol CO₂ m⁻² s⁻¹ and both pressures
in kPa. The air pressure matters when comparing sites at different elevations.

```@example buckley
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

stomata = Buckley(Emax_mmol=6.0, p_nmol=150.0, b0=0.3)
scene = CompositeModel(stomata;
    status=Status(A=5.3, Aₘ=20.0, Dₗ=0.8),
    environment=(P=80.0, duration=Minute(1),),
)
run!(scene)
leaf = only(model_objects(scene)).status
(water=leaf.Gₗw, carbon_dioxide=leaf.Gₛ)
```

In this example, the difference in water vapour mole fractions is
10 mmol/mol. Multiplying it by the predicted water conductance of
0.3 mol m⁻² s⁻¹ gives 3 mmol m⁻² s⁻¹, half the specified maximum.
This calculation assumes negligible boundary-layer resistance.

## Use the water conductance to predict temperature

With prescribed carbon inputs and vapour pressure difference, Buckley
can supply `Gₗw` to [`SteadyLeafEnergy`](@ref). PlantSimEngine runs the
two applications in order. The estimated temperature does not change
the supplied `Dₗ` in this calculation.

```@example buckley
air = Atmosphere(T=25.0, P=100.0, Wind=1.0, Rh=0.6, duration=Minute(5))
function canopy(n)
    leaves = [Object(i; scale=:Leaf, status=Status(A=5.3, Aₘ=20.0, Dₗ=1.0,
        Ra_SW_f=100.0 * mod1(i, 4), Ri_LW_f=2 * black_body(air.T), Gbₕ=0.015))
        for i in 1:n]
    CompositeModel(leaves...; environment=air, applications=(
        ModelSpec(stomata; on=Many(scale=:Leaf)),
        ModelSpec(SteadyLeafEnergy(); on=Many(scale=:Leaf)),
    ))
end
result = run!(canopy(4))
[(final_state(result, i).Gₗw, final_state(result, i).Tₗ) for i in 1:4]
```

For a larger canopy, import the driver for your device and use the same
model declarations. With PlantSimEngine 0.16.1 or later, strict execution
reports an error if either batch cannot run on the device.

```julia
import Metal  # or CUDA, AMDGPU or oneAPI
gpu = run!(canopy(2048); executor=PlantSimEngine.GPU(strict=true))
final_state(gpu, 1).Tₗ
```

## Parameters and units

The model uses the equations

```math
b=A_m-A+b_0, \qquad \Delta w=1000\,D_\ell/P,
\qquad g_{sw}=\frac{E_m b}{p + b\,\Delta w}.
```

| Symbol | Name | Meaning |
|:--|:--|:--|
| ``E_m`` | `Emax_mmol` | Maximum transpiration rate in mmol H₂O m⁻² s⁻¹ |
| ``p`` | `p_nmol` | Value of ``b\,\Delta w`` at half maximum transpiration, in nmol m⁻² s⁻¹ |
| ``b_0`` | `b0` | Basal opening potential in µmol CO₂ m⁻² s⁻¹ |
| ``A`` | `A` | Current net CO₂ assimilation |
| ``A_m`` | `Aₘ` | CO₂-saturated net assimilation at the current irradiance |
| ``D_\ell`` | `Dₗ` | Leaf-to-air vapour pressure difference |
| ``P`` | `P` | Atmospheric pressure |

For C₃ leaves, the article uses ``A_m=J/4-R_d`` with the potential electron
transport rate at the current light level. In darkness ``A_m=A=-R_d`` and
the basal term alone drives opening. The model requires ``A_m\ge A`` and
nonnegative evaporative demand. The water conductance excludes the cuticle.
The CO₂ conductance uses the diffusivity ratio in `Constants().Gsc_to_Gsw`
unless you pass different constants to `run!`.

The parameter combinations ``E_m=K(\Psi_s-\Psi_c)`` and ``p=K/s`` follow
from Eq. 3a. Fixing them holds hydraulic supply constant across the run.
To compare water regimes, use parameters appropriate for each regime.

!!! note "Scope of the carbon inputs"
    The package evaluates the conductance equation with the carbon inputs
    you supply. The paper also describes a cubic solver for joint assimilation
    and conductance. The existing affine solver in [`Fvcb`](@ref) and the
    [`CuticularConductance`](@ref) wrapper cannot represent this equation.

The regression tests compare conditional water conductance with four outputs
from the [authors' R implementation](https://zenodo.org/records/21105704)
using its own assimilation inputs. They cover darkness, two irradiances
and a warm, dry treatment. Evaluating a species still requires independent
measurements.
