"""
    SteadyLeafEnergy(; aₛₕ=2, aₛᵥ=1, ε=0.955)

Steady leaf temperature `Tₗ` (°C) and energy fluxes `Rn`, `Ra_LW_f`, `H` and
`λE` (W m⁻²) from a nonlinear balance following
[Schymanski and Or (2017)](https://doi.org/10.5194/hess-21-685-2017), Eqs. 1–6.

Supply absorbed shortwave `Ra_SW_f` and incident longwave `Ri_LW_f` (W m⁻²)
summed across faces per unit one-sided leaf area. `Gbₕ` is the heat boundary
conductance of one face (m s⁻¹). `Gₗw` is the total surface conductance to
water vapour (mol H₂O m⁻² s⁻¹) across the leaf, excluding the boundary layer.

`aₛₕ` counts faces exchanging heat and radiation. `aₛᵥ` counts transpiring
faces and scales only the boundary conductance to water vapour. `ε` denotes
thermal emissivity. Conductances remain fixed during the temperature solve.
Use [`Monteith`](@ref) for iterative coupling with photosynthesis.
"""
struct SteadyLeafEnergy{T} <: AbstractEnergy_BalanceModel
    aₛₕ::Int
    aₛᵥ::Int
    ε::T
    function SteadyLeafEnergy(; aₛₕ=2, aₛᵥ=1, ε=0.955)
        aₛₕ in (1, 2) && aₛᵥ in (1, 2) && aₛᵥ <= aₛₕ && 0 < ε <= 1 ||
            throw(ArgumentError("Require one or two faces with aₛᵥ ≤ aₛₕ and 0 < ε ≤ 1"))
        new{typeof(float(ε))}(aₛₕ, aₛᵥ, float(ε))
    end
end

Base.eltype(::SteadyLeafEnergy{T}) where {T} = T
PlantSimEngine.inputs_(::SteadyLeafEnergy) = (
    Ra_SW_f=PlantSimEngine.Required(Real), Ri_LW_f=PlantSimEngine.Required(Real),
    Gbₕ=PlantSimEngine.Required(Real), Gₗw=PlantSimEngine.Required(Real))
PlantSimEngine.environment_inputs_(::SteadyLeafEnergy) = (T=0.0, P=0.0, e=0.0, ρ=0.0, λ=0.0)
function PlantSimEngine.outputs_(m::SteadyLeafEnergy)
    z = zero(m.ε)
    return (Tₗ=z, Rn=z, Ra_LW_f=z, H=z, λE=z)
end

function PlantSimEngine.variable_contracts_(::SteadyLeafEnergy)
    flux = LEAF_IRRADIANCE_CONTRACT
    conductance = PlantSimEngine.VariableContract(unit=:metre, basis=:object,
        temporal=:second, aggregation=:rate, extent=:intensive)
    temperature = PlantSimEngine.VariableContract(unit=:degree_celsius, basis=:object,
        temporal=:instantaneous, aggregation=:state, extent=:intensive)
    return (Ra_SW_f=flux, Ri_LW_f=flux, Gbₕ=conductance, Gₗw=LEAF_WATER_CONDUCTANCE_CONTRACT,
        Tₗ=temperature, Rn=flux, Ra_LW_f=flux, H=flux, λE=flux)
end

function PlantSimEngine.output_policy(::Type{<:SteadyLeafEnergy})
    mean = PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted())
    return (Tₗ=mean, Rn=mean, Ra_LW_f=mean, H=mean, λE=mean)
end
PlantSimEngine.Authoring.model_metadata(::SteadyLeafEnergy) = (
    hypothesis="A uniform leaf temperature balances radiation, convection and vapour exchange at fixed conductances.",
    reference="Schymanski and Or (2017), Eqs. 1–6. https://doi.org/10.5194/hess-21-685-2017",
    maturity=:steady_state,
    validation="Chamber calculations for 33 cases, including 14 measurements on an artificial leaf.",
)

function _steady_failure(s, context, residual)
    isnothing(residual) &&
        throw(ArgumentError("Invalid SteadyLeafEnergy radiation, conductance or atmosphere"))
    throw(DomainError(residual, "No resolved leaf energy balance in [-80, 100] °C"))
end

function PlantSimEngine.run!(m::SteadyLeafEnergy, s, env, c=PlantMeteo.Constants(), context=nothing)
    vals = (s.Ra_SW_f, s.Ri_LW_f, s.Gbₕ, s.Gₗw, env.T, env.P, env.e, env.ρ, env.λ)
    all(isfinite, vals) && s.Ra_SW_f >= 0 && s.Ri_LW_f >= 0 && s.Gbₕ >= 0 && s.Gₗw >= 0 &&
        -80 <= env.T <= 100 && 0 <= env.e < env.P && env.ρ > 0 && env.λ > 0 ||
        return _steady_failure(s, context, nothing)

    # Eq. 6 and B2. Put the two whole-leaf resistances in series.
    glw = mol_to_ms(s.Gₗw, env.T, env.P, c.R, c.K₀)
    gbw = m.aₛᵥ * gbh_to_gbw(s.Gbₕ, c.Gbₕ_to_Gbₕ₂ₒ)
    gtw = iszero(glw) ? zero(glw) : gbw / (1 + gbw / glw)
    # Steady state has zero heat storage and no film limiting transpiration.
    p = (incoming=s.Ra_SW_f + m.ε * s.Ri_LW_f, emission=m.aₛₕ * m.ε * c.σ,
        heat_transfer=m.aₛₕ * env.ρ * c.Cₚ * s.Gbₕ, air=float(env.T),
        previous=env.T, inertia=zero(m.ε), water=oftype(m.ε, Inf),
        transfer=gtw * 1000 * c.Mₕ₂ₒ / c.R, vapour=env.e / (env.T - c.K₀), latent=env.λ)
    f = _surface_solution(p, c, context)
    abs(f.residual) <= _literal(f.T, 0.01) ||
        return _steady_failure(s, context, f.residual)
    s.Tₗ, s.Rn, s.Ra_LW_f, s.H, s.λE = f.T, f.Rn, f.Rn - s.Ra_SW_f, f.H, f.latent
    return nothing
end
