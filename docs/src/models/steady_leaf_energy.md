# Leaf temperature with prescribed conductance

How warm does a leaf get when its stomata close? With [`SteadyLeafEnergy`](@ref)
you can change the water conductance while holding radiation, airflow and
humidity fixed. This example places the leaf between chamber walls at 25 °C.

```@example steady_leaf
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

air = Atmosphere(T=25., P=101.3, Wind=1., Rh=0.6, duration=Minute(1))
c = Constants()
longwave = 2 * c.σ * (air.T - c.K₀)^4

function leaf_balance(g)
    scene = CompositeModel(SteadyLeafEnergy(); environment=air,
        status=Status(Ra_SW_f=350., Ri_LW_f=longwave, Gbₕ=0.015, Gₗw=g))
    run!(scene)
    s = only(model_objects(scene)).status
    return (water_conductance=g, temperature=s.Tₗ, sensible=s.H,
        latent=s.λE, residual=s.Rn - s.H - s.λE)
end

leaf_balance.([0.25, 0.05, 0.0])
```

As the water pathway closes, evaporative cooling falls. The warmer leaf
loses more heat by convection and longwave emission. Setting `Gₗw=0` seals
all water pathways, including any cuticular contribution.

To supply `Gₗw` from another model, see the
[Buckley canopy example](buckley.md#Use-the-water-conductance-to-predict-temperature).
It runs both applications on the CPU or with the optional GPU executor.

## Specifying forcing per unit leaf area

Use the area of **one face** as the denominator throughout. The chamber
walls illuminate both faces, hence the factor of two in `longwave`.

| Input | Meaning | Unit |
|:--|:--|:--|
| `Ra_SW_f` | Absorbed shortwave summed over faces | W m⁻² |
| `Ri_LW_f` | Incident longwave summed over faces, before absorption | W m⁻² |
| `Gbₕ` | Boundary conductance for heat on one face | m s⁻¹ |
| `Gₗw` | Total leaf-surface conductance to water, excluding the air boundary layer | mol H₂O m⁻² s⁻¹ |

Two faces exchange heat and radiation by default (`aₛₕ=2`). If both transpire,
set `aₛᵥ=2`. This doubles the boundary conductance for water. Supply `Gₗw`
as the sum across transpiring faces, counting each once. Air temperature,
pressure, vapour pressure, density and latent heat come from `air`.
Wind affects the result only through the prescribed `Gbₕ`.

## Energy balance

Following [Schymanski and Or (2017), Eqs. 1–6](https://doi.org/10.5194/hess-21-685-2017),
the model solves for one uniform leaf temperature. With temperatures in
kelvin and vapour pressures in pascals, the fluxes in W m⁻² satisfy

```math
\begin{aligned}
R_n &= R_{\mathrm{SW,abs}} +
  \underbrace{\varepsilon (R_{\mathrm{LW,in}} - a_{sh}\sigma T_l^4)}_{\mathrm{Ra\_LW\_f}},\\
H &= a_{sh}\rho c_p G_{bh}(T_l - T_a),\\
\lambda E &= \frac{\lambda M_w g_{tw}}{R}
  \left(\frac{e_s(T_l)}{T_l} - \frac{e_a}{T_a}\right),\\
0 &= R_n - H - \lambda E.
\end{aligned}
```

The model converts `Gₗw` to m s⁻¹ at air temperature and pressure, then
adds its resistance in series with the boundary resistance to obtain
``g_{tw}``. It evaluates saturation at each trial temperature using
`PlantMeteo.e_sat`. The solution reports `Tₗ` in °C. Positive `H` and `λE`
represent heat loss. Negative `λE` indicates inward vapour transport.
An unresolved energy balance between −80 and 100 °C raises a `DomainError`.

Use [`Monteith`](@ref) when photosynthesis and conductance should respond
to the evolving leaf temperature. Use [`SurfaceEnergy`](@ref) to track
intercepted water on a non-transpiring organ. This steady balance holds
both conductances fixed and stores neither water nor heat.

## Numerical check

The tests compare 33 chamber cases from figures 6a, 8a and 8b with the
authors' numerical solutions. They prescribe the published boundary
coefficients and wall temperature. Repeating the calculation with the
paper's saturation law (Eq. B5) isolates the energy solver. The default
PlantMeteo saturation law gives temperatures within 0.1 °C and latent
fluxes within 7 W m⁻² of those solutions.

Figure 6a also includes **14 measurements on an artificial leaf**. With the
published boundary coefficients, mean absolute errors against those
measurements are 0.54 °C for leaf temperature and 9.02 W m⁻² for latent
heat flux. Field performance on living leaves remains to be evaluated.
