"""
Struct to hold parameter and values for the energy model close to the one in
Monteith and Unsworth (2013)

# Arguments

- `aₛₕ = 2`: number of faces of the object that exchange sensible heat fluxes
- `aₛᵥ = 1`: number of faces of the object that exchange latent heat fluxes (hypostomatous => 1)
- `ε = 0.955`: emissivity of the object
- `maxiter = 10`: maximal number of iterations allowed to close the energy balance
- `ΔT = 0.01` (°C): maximum absolute temperature correction before damping

# Examples

```julia
energy_model = Monteith() # a leaf in an illuminated chamber
```
"""
struct Monteith{T,S} <: AbstractEnergy_BalanceModel
    aₛₕ::S
    aₛᵥ::S
    ε::T
    maxiter::S
    ΔT::T
end

function Monteith(; aₛₕ=2, aₛᵥ=1, ε=0.955, maxiter=10, ΔT=0.01)
    param_int = promote(aₛₕ, aₛᵥ, maxiter)
    param_float = promote(ε, ΔT)
    Monteith(param_int[1], param_int[2], param_float[1], param_int[3], param_float[2])
end

function PlantSimEngine.inputs_(::Monteith)
    (
        Ra_SW_f=PlantSimEngine.Required(Real),
        sky_fraction=PlantSimEngine.Required(Real),
        d=PlantSimEngine.Required(Real),
    )
end

PlantSimEngine.variable_contracts_(::Monteith) = (
    Ra_SW_f=LEAF_IRRADIANCE_CONTRACT,
    Gₛ=STOMATAL_CO2_CONDUCTANCE_CONTRACT,
    Gₗw=LEAF_WATER_CONDUCTANCE_CONTRACT,
)

PlantSimEngine.environment_inputs_(::Monteith) = (
    T=0.0,
    Cₐ=0.0,
    Rh=0.0,
    P=0.0,
    ε=0.0,
    Wind=0.0,
    γ=0.0,
    VPD=0.0,
    Δ=0.0,
    ρ=0.0,
)

function PlantSimEngine.outputs_(::Monteith)
    (
        Tₗ=-Inf, Rn=-Inf, Ra_LW_f=-Inf, H=-Inf, λE=-Inf, Cₛ=-Inf, Cᵢ=-Inf, C꜀=-Inf,
        A=-Inf, Gₛ=-Inf, Gₗw=-Inf, Gbₕ=-Inf, Dₗ=-Inf, Gbc=-Inf, iter=typemin(Int)
    )
end

Base.eltype(x::Monteith) = typeof(x).parameters[1]
# Multi-rate default for energy balance: keep relatively fine cadence.
PlantSimEngine.timestep_hint(::Type{<:Monteith}) = (
    required=(Dates.Minute(1), Dates.Hour(2)),
    preferred=Dates.Hour(1)
)
PlantSimEngine.output_policy(::Type{<:Monteith}) = (
    A=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),
    Tₗ=PlantSimEngine.Integrate(PlantMeteo.MeanReducer()),
    Rn=PlantSimEngine.Integrate(PlantMeteo.RadiationEnergy()), # W m-2 to MJ m-2 timestep-1
    Ra_LW_f=PlantSimEngine.Integrate(PlantMeteo.RadiationEnergy()),
    H=PlantSimEngine.Integrate(PlantMeteo.RadiationEnergy()),
    λE=PlantSimEngine.Integrate(PlantMeteo.RadiationEnergy()),
    Cₛ=PlantSimEngine.Integrate(PlantMeteo.MeanReducer()),
    Cᵢ=PlantSimEngine.Integrate(PlantMeteo.MeanReducer()),
    C꜀=PlantSimEngine.Integrate(PlantMeteo.MeanReducer()),
    Gₛ=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),
    Gₗw=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),
    Gbₕ=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),
    Dₗ=PlantSimEngine.Integrate(PlantMeteo.MeanReducer()),
    Gbc=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),
    iter=PlantSimEngine.Integrate(PlantMeteo.MeanReducer())
)

PlantSimEngine.dep(::Monteith) = (
    photosynthesis=PlantSimEngine.Call(
        PlantSimEngine.One(within=PlantSimEngine.Self(), process=:photosynthesis),
    ),
)

"""
    run!(model::Monteith, status, environment, constants=Constants(), context=nothing)

Leaf energy balance according to Monteith and Unsworth (2013), and corrigendum from
Schymanski et al. (2017). The computation is close to the one from the MAESPA model (Duursma
et al., 2012, Vezy et al., 2018) here. The leaf temperature is computed iteratively to close
the energy balance using the mass flux (~ Rn - λE).

# Arguments

- `model::Monteith`: the selected energy-balance model.
- the declared photosynthesis hard-call target owns its coupled model parameters.
- `status`: the state shared by the coupled leaf applications, including:
    - `Ra_SW_f` (W m[leaf]⁻²): net shortwave radiation (PAR + NIR) on
      the reference leaf surface-area basis (`:surface_area`). Geometry-resolved
      light uses the same mesh surface area and couples directly; canopy
      radiation requires an explicit ground-to-mean-leaf conversion.
    - `sky_fraction` (0-2): view factor between the object and the sky for both faces (see details).
    - `d` (m): characteristic dimension, *e.g.* leaf width (see eq. 10.9 from Monteith and Unsworth, 2013).
    - `Gₗw` (mol H₂O m⁻² s⁻¹): leaf-surface water conductance, supplied by
      the called gas-exchange model or prescribed explicitly for energy-only
      simulations. It excludes the atmospheric boundary layer. Monteith
      publishes its accepted trial value together with `Gₛ` and `A`.
- `environment`: meteorology structure, see [`Atmosphere`](https://palmstudio.github.io/PlantMeteo.jl/stable/#PlantMeteo.Atmosphere)
- `constants = PlantMeteo.Constants()`: physical constants. See `PlantMeteo.Constants` for more details

# Details

The sky_fraction in the variables is equal to 2 if all the leaf is viewing is sky (e.g. in a
controlled chamber), 1 if the leaf is *e.g.* up on the canopy where the upper side of the
leaf sees the sky, and the side bellow sees soil + other leaves that are all considered at
the same temperature than the leaf, or less than 1 if it is partly shaded.

# Notes

Near air temperature, free convection can make successive temperature corrections
alternate and decay slowly. From the fifth trial, a sign change halves the step
fraction (down to 1/64) if the correction retains at least half the previous
magnitude and a quarter of the one before that. This avoids damping a lone
rebound after a rapid decrease. The convergence test uses the full correction. `iter` counts rejected
trials. If it reaches `maxiter`, the reported fluxes and temperature describe
the last evaluated trial and convergence was not achieved.

If you want the algorithm to print a message whenever it does not reach convergence, use the
debugging mode by executing this in the REPL: `ENV["JULIA_DEBUG"] = PlantBiophysics`.

More information [here](https://docs.julialang.org/en/v1/stdlib/Logging/#Environment-variables).

# Examples

```julia
using PlantBiophysics, PlantMeteo, PlantSimEngine, Dates
environment = Atmosphere(T = 22.0, Wind = 0.8333, P = 101.325, Rh = 0.4490995, duration = Hour(1))
scene = CompositeModel(
    Monteith(),
    Fvcb(),
    Medlyn(0.03, 12.0);
    status=Status(Ra_SW_f=13.747, sky_fraction=1.0, aPPFD=1500.0, d=0.03),
    environment=environment,
)
run!(scene)
leaf = only(model_objects(scene))
(leaf.status.Rn, leaf.status.Ra_LW_f, leaf.status.A)
```

# References

Duursma, R. A., et B. E. Medlyn. 2012. « MAESPA: a model to study interactions between water
limitation, environmental drivers and vegetation function at tree and stand levels, with an
example application to [CO2] × drought interactions ». Geoscientific Model Development 5 (4):
919‑40. https://doi.org/10.5194/gmd-5-919-2012.

Monteith, John L., et Mike H. Unsworth. 2013. « Chapter 13 - Steady-State Heat Balance: (i)
Water Surfaces, Soil, and Vegetation ». In Principles of Environmental Physics (Fourth Edition),
edited by John L. Monteith et Mike H. Unsworth, 217‑47. Boston: Academic Press.

Schymanski, Stanislaus J., et Dani Or. 2017. « Leaf-Scale Experiments Reveal an Important
Omission in the Penman–Monteith Equation ». Hydrology and Earth System Sciences 21 (2): 685‑706.
https://doi.org/10.5194/hess-21-685-2017.

Vezy, Rémi, Mathias Christina, Olivier Roupsard, Yann Nouvellon, Remko Duursma, Belinda Medlyn,
Maxime Soma, et al. 2018. « Measuring and modelling energy partitioning in canopies of varying
complexity using MAESPA model ». Agricultural and Forest Meteorology 253‑254 (printemps): 203‑17.
https://doi.org/10.1016/j.agrformet.2018.02.005.
"""
function PlantSimEngine.run!(model::Monteith, status, environment, constants=PlantMeteo.Constants(), context=nothing)

    # Initialisations
    status.Tₗ = environment.T - _literal(environment.T, 0.2)
    vapor_pressure = _leaf_esat(context, environment.T) * environment.Rh
    forced = gbₕ_forced(environment.Wind, status.d)
    status.Cₛ = environment.Cₐ
    status.Dₗ = _leaf_esat(context, status.Tₗ) - vapor_pressure
    γˢ = Rbₕ = zero(environment.T)
    status.Rn = status.Ra_SW_f
    photo = PlantSimEngine.call_model(context, :photosynthesis)
    iter = zero(model.maxiter)
    previous_step = older_step = zero(status.Tₗ)
    fraction = _literal(environment.T, 1.0)

    # Iterative resolution of the energy balance
    for i in one(model.maxiter):model.maxiter

        # FvcbIter needs the boundary conductance for the *current* trial,
        # including the first one. It cannot read a previous step's Gbc.
        # Leaf boundary conductance for heat (m s-1), one sided:
        status.Gbₕ = gbₕ_free(environment.T, status.Tₗ, status.d, constants.Dₕ₀) + forced
        # NB, in MAESPA we use Rni so we add the radiation conductance also (not here)

        # Leaf boundary resistance for heat (s m-1):
        Rbₕ = 1 / status.Gbₕ

        # Leaf boundary resistance for water vapor (s m-1):
        Rbᵥ = 1 / gbh_to_gbw(status.Gbₕ, constants.Gbₕ_to_Gbₕ₂ₒ)

        # FvcbIter computes Cₛ internally and needs the total conductance
        # across all exchanging faces. Monteith reports Gbc per face.
        Gbc = ms_to_mol(status.Gbₕ, environment.T, environment.P, constants.R, constants.K₀) /
              constants.Gbc_to_Gbₕ
        status.Gbc = photo isa FvcbIter ? Gbc * model.aₛᵥ : Gbc

        # Update A, Gₛ, Gₗw, Cᵢ on the shared status:
        # Monteith owns A, Gₛ, Gₗw, and Cᵢ; photosynthesis calls are unpublished trials.
        PlantSimEngine.run_call!(
            context,
            :photosynthesis;
            sampled_environment=environment,
            publish=false,
        )
        status.Gbc = Gbc

        # Leaf-surface resistance to water vapour, including any cuticular
        # pathway. The gas-exchange call supplies Gₗw explicitly; Monteith does
        # not infer it from CO₂ conductance. A zero value means no water loss.
        if !(isfinite(status.Gₗw) && status.Gₗw >= zero(status.Gₗw))
            return _invalid_water_conductance(context, status)
        end
        Rsᵥ = 1 / mol_to_ms(status.Gₗw, environment.T,
            environment.P, constants.R, constants.K₀)

        # Re-computing the net radiation according to simulated leaf temperature:
        status.Ra_LW_f = net_longwave_radiation(status.Tₗ, environment.T, model.ε, environment.ε,
            status.sky_fraction, constants.K₀, constants.σ)
        #= ? NB: we use the sky fraction here (0-2) instead of the view factor (0-1) because:
            - we consider both sides of the leaf at the same time (1 -> leaf sees sky on one face)
            - we consider all objects in the scene have the same temperature as the leaf
            of interest except the atmosphere. So the leaf exchange thermal energy_balance only with
            the atmosphere. =#
        # status.Ra_LW_f = (grey_body(environment.T,1.0) - grey_body(status.Tₗ, 1.0))*status.sky_fraction

        status.Rn = status.Ra_SW_f + status.Ra_LW_f

        # Update Cₛ using boundary layer conductance to CO₂ and assimilation:
        status.Cₛ = min(environment.Cₐ, environment.Cₐ - status.A / (status.Gbc * model.aₛᵥ))

        # Apparent value of psychrometer constant (kPa K−1)
        γˢ = γ_star(environment.γ, model.aₛₕ, model.aₛᵥ, Rbᵥ, Rsᵥ, Rbₕ)

        status.λE = latent_heat(status.Rn, environment.VPD, γˢ, Rbₕ, environment.Δ, environment.ρ,
            model.aₛₕ, constants.Cₚ)

        # If potential evaporation is needed, here is how to compute it:
        # γˢₑ = γ_star(environment.γ, energy_balance.aₛₕ, 1, Rbᵥ, 1.0e-9, Rbₕ) # Rsᵥ is inf. low
        # Ev = latent_heat(status.Rn, environment.VPD, γˢₑ, Rbₕ, environment.Δ, environment.ρ, energy_balance.aₛₕ, constants.Cₚ)

        Tₗ_new = environment.T + (status.Rn - status.λE) /
                           (environment.ρ * constants.Cₚ * (model.aₛₕ / Rbₕ))

        step = Tₗ_new - status.Tₗ
        abs(step) <= model.ΔT && break
        iter = i
        # Do not publish an unevaluated temperature alongside the last trial's fluxes.
        i == model.maxiter && break

        # Free convection varies as |Tₗ - Tair|^(1/4). Let the initial gas-exchange
        # trials settle, then damp alternating corrections that contract too slowly.
        if i >= 5 && (step < zero(step)) != (previous_step < zero(previous_step)) &&
                abs(step) >= abs(previous_step) / 2 && abs(step) >= abs(older_step) / 4
            fraction = max(fraction / 2, _literal(fraction, 1 / 64))
        end
        older_step, previous_step = previous_step, step
        status.Tₗ = isone(fraction) ? Tₗ_new : status.Tₗ + fraction * step

        # Vapour pressure difference between the surface and the saturation vapour pressure:
        status.Dₗ = _leaf_esat(context, status.Tₗ) - vapor_pressure
    end

    status.H = sensible_heat(status.Rn, environment.VPD, γˢ, Rbₕ, environment.Δ, environment.ρ,
        model.aₛₕ, constants.Cₚ)

    # Publish chloroplast CO₂ from the accepted transport trial. The
    # standard models assume no mesophyll resistance, hence C꜀ = Cᵢ.
    if photo isa Union{Fvcb,FvcbIter,ConstantAGs}
        status.C꜀ = status.Cᵢ
    end
    status.iter = iter

    _check_balance(context, iter, model.maxiter)

    nothing
end

"""
    latent_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ, Cₚ)
    latent_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ)

λE -the latent heat flux (W m-2)- using the Monteith and Unsworth (2013) definition corrected by
Schymanski et al. (2017), eq.22.

- `Rn` (W m-2): net radiation. Carefull: not the isothermal net radiation
- `VPD` (kPa): air vapor pressure deficit
- `γˢ` (kPa K−1): apparent value of psychrometer constant (see `PlantMeteo.γ_star`)
- `Rbₕ` (s m-1): resistance for heat transfer by convection, i.e. resistance to sensible heat
- `Δ` (KPa K-1): rate of change of saturation vapor pressure with temperature (see `PlantMeteo.e_sat_slope`)
- `ρ` (kg m-3): air density of moist air.
- `aₛₕ` (1,2): number of sides that exchange energy for heat (2 for leaves)
- `Cₚ` (J K-1 kg-1): specific heat of air for constant pressure

# References

Monteith, J. and Unsworth, M., 2013. Principles of environmental physics: plants, animals, and the atmosphere. Academic Press. See eq. 13.33.

Schymanski et al. (2017), Leaf-scale experiments reveal an important omission in the Penman–Monteith equation,
Hydrology and Earth System Sciences. DOI: https://doi.org/10.5194/hess-21-685-2017. See equ. 22.

# Examples

```julia
Tₐ = 20.0 ; P = 100.0 ;
ρ = air_density(Tₐ, P) # in kg m-3
Δ = e_sat_slope(Tₐ)

latent_heat(300.0, 2.0, 0.1461683, 50.0, Δ, ρ, 2.0)
```
"""
function latent_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ, Cₚ)
    (Δ * Rn + ρ * Cₚ * VPD * (aₛₕ / Rbₕ)) / (Δ + γˢ)
end

function latent_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ)
    latent_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ, PlantMeteo.Constants().Cₚ)
end


"""
    sensible_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ, Cₚ)
    sensible_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ)

H -the sensible heat flux (W m-2)- using the Monteith and Unsworth (2013) definition corrected by
Schymanski et al. (2017), eq.22.

- `Rn` (W m-2): net radiation. Carefull: not the isothermal net radiation
- `VPD` (kPa): air vapor pressure deficit
- `γˢ` (kPa K−1): apparent value of psychrometer constant (see `PlantMeteo.γ_star`)
- `Rbₕ` (s m-1): resistance for heat transfer by convection, i.e. resistance to sensible heat
- `Δ` (KPa K-1): rate of change of saturation vapor pressure with temperature (see `PlantMeteo.e_sat_slope`)
- `ρ` (kg m-3): air density of moist air.
- `aₛₕ` (1,2): number of sides that exchange energy for heat (2 for leaves)
- `Cₚ` (J K-1 kg-1): specific heat of air for constant pressure

# References

Monteith, J. and Unsworth, M., 2013. Principles of environmental physics: plants, animals, and the atmosphere. Academic Press. See eq. 13.33.

Schymanski et al. (2017), Leaf-scale experiments reveal an important omission in the Penman–Monteith equation,
Hydrology and Earth System Sciences. DOI: https://doi.org/10.5194/hess-21-685-2017. See equ. 22.

# Examples

```julia
Tₐ = 20.0 ; P = 100.0 ;
ρ = air_density(Tₐ, P) # in kg m-3
Δ = PlantMeteo.e_sat_slope(Tₐ)

sensible_heat(300.0, 2.0, 0.1461683, 50.0, Δ, ρ, 2.0)
```
"""
function sensible_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ, Cₚ)
    # At zero water conductance the vapour resistance is infinite. The
    # limiting latent flux is zero, so all net radiation leaves as heat.
    isinf(γˢ) && return Rn
    (γˢ * Rn - ρ * Cₚ * VPD * (aₛₕ / Rbₕ)) / (Δ + γˢ)
end

function sensible_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ)
    sensible_heat(Rn, VPD, γˢ, Rbₕ, Δ, ρ, aₛₕ, PlantMeteo.Constants().Cₚ)
end


_leaf_esat(context, T) = PlantMeteo.e_sat(T)

function _invalid_water_conductance(context, status)
    throw(DomainError(status.Gₗw,
        "Monteith requires finite Gₗw ≥ 0 from gas exchange or an explicit prescribed value"))
end

function _check_balance(context, iter, maxiter)
    iter == maxiter && @debug "`run!` algorithm did not converge. Please check the value."
    return nothing
end
