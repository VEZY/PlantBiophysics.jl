"""
Tuzet et al. (2003) stomatal conductance model for CO₂.

# Arguments

- `g0`: intercept (mol CO₂ m⁻² s⁻¹).
- `g1`: slope (dimensionless).
- `Ψᵥ`: reference potential of the stomatal response (MPa).
- `sf`: sensitivity factor for stomatal closure (MPa⁻¹).
- `Γ`: CO₂ compensation point (μmol mol⁻¹).
- `gs_min`: residual conductance (mol CO₂ m⁻² s⁻¹).

# Variables 

- `Ψₗ`: leaf water potential (MPa).
- `Cₛ`: CO₂ concentration at the leaf surface (μmol mol⁻¹).
- `A`: CO₂ assimilation rate (μmol m⁻² s⁻¹).
- `Gₛ`: stomatal conductance (mol CO₂ m⁻² s⁻¹).

# Note

The CO₂ compensation point represents the concentration of CO₂ at which photosynthesis and respiration are balanced, 
and it is typically a small positive value around 30–50 μmol mol⁻¹ under normal atmospheric conditions.

This implementation uses Cₛ instead of Cᵢ. 

# Examples

```julia
using PlantMeteo, PlantSimEngine, PlantBiophysics, Dates
meteo = Atmosphere(T = 20.0, Wind = 1.0, P = 101.3, Rh = 0.65, duration = Hour(1))

scene = CompositeModel(
    Tuzet(0.03, 12.0, -1.5, 2.0, 30.0);
    # Prescribe assimilation (µmol CO₂ m⁻² s⁻¹) for this standalone model.
    status=Status(A=20.0, Cₛ=380.0, Ψₗ=-1.0),
    environment=meteo,
)
run!(scene)
```

# References

Tuzet, A., Perrier, A., & Leuning, R. (2003). A coupled model of stomatal conductance, photosynthesis and transpiration. Plant, Cell & Environment, 26(7), 1097-1116.
"""
struct Tuzet{T} <: AbstractStomatal_ConductanceModel
    g0::T
    g1::T
    Ψᵥ::T
    sf::T
    Γ::T
    gs_min::T
end

Tuzet(g0, g1, Ψᵥ, sf, Γ, gs_min=oftype(float(g0), 0.001)) = Tuzet(promote(g0, g1, Ψᵥ, sf, Γ, gs_min)...)
Tuzet(; g0, g1, Ψᵥ, sf, Γ, gs_min=oftype(float(g0), 0.001)) = Tuzet(g0, g1, Ψᵥ, sf, Γ, gs_min)

function PlantSimEngine.inputs_(::Tuzet)
    (Ψₗ=PlantSimEngine.Required(Real), Cₛ=PlantSimEngine.Required(Real), A=PlantSimEngine.Required(Real),)
end

function PlantSimEngine.outputs_(::Tuzet)
    (Gₛ=-Inf, Gₗw=-Inf)
end

PlantSimEngine.variable_contracts_(::Tuzet) = (
    Ψₗ=WATER_POTENTIAL_CONTRACT,
    Gₛ=STOMATAL_CO2_CONDUCTANCE_CONTRACT,
    Gₗw=LEAF_WATER_CONDUCTANCE_CONTRACT,
)

Base.eltype(::Tuzet{T}) where T = T

"""
    gs_closure(model::Tuzet, status, environment, constants=nothing, context=nothing)

Stomatal closure for CO₂ according to Tuzet et al. (2003).

# Arguments

- `::Tuzet`: an instance of the `Tuzet` model type.
- `status`: A status struct holding the variables for the models.
- `environment`: sampled environment, see [`Atmosphere`](https://palmstudio.github.io/PlantMeteo.jl/stable/#PlantMeteo.Atmosphere). Is not used in this model.
- `constants`: A constants struct holding the constants for the models. Is not used in this model.
- `context`: PlantSimEngine runtime context. It is not used in this model.

# Details

The stomatal conductance is calculated as:

    FPSIF = (1 + exp(sf * psiv)) / (1 + exp(sf * (psiv - Ψₗ)))
    slope = (g1 / (Cₛ - Γ)) * FPSIF
    Gₛ = max(gs_min, g0 + slope * A)

where `Γ` is the CO₂ compensation point. This function returns `slope`.
"""
function gs_closure(m::Tuzet, status, environment, constants=nothing, context=nothing)
    fpsif = (1 + exp(m.sf * m.Ψᵥ)) / (1 + exp(m.sf * (m.Ψᵥ - status.Ψₗ)))
    (m.g1 / (status.Cₛ - m.Γ)) * fpsif
end

PlantSimEngine.timestep_hint(::Type{<:Tuzet}) = (
    required=(Dates.Minute(1), Dates.Hour(6)),
    preferred=Dates.Hour(1)
)
