"""
    SurfaceEnergy(; water_capacity, initial_water=0, heat_capacity=0,
                    initial_temperature=nothing, ε=0.955)

Energy and liquid water balance of a non-transpiring surface. Use the actual
exposed area for all inputs. Supply absorbed shortwave `Ra_SW_f`, incident
thermal radiation `Ri_LW_f` (W m⁻²), boundary conductance for heat `Gbₕ`
(m s⁻¹) and optionally intercepted liquid `water_input` (kg m⁻² per step).

`water_capacity` and `initial_water` are kg m⁻². Zero capacity selects an
ideal dry surface without phase change. For positive capacity, the film
can evaporate, dry out or accumulate dew. Positive `evaporation` denotes
water loss, negative values condensation. Excess drains as `runoff`.
All three amounts, including the remaining `surface_water`, are kg m⁻².
A nonzero areal `heat_capacity` (J m⁻² K⁻¹) requires an initial temperature
in °C. Each scheduled call advances one environment interval.

The energy balance uses a single temperature per surface. It assumes
liquid water, negligible heat input from deposited water, and no exchange
with internal tissues other than lumped heat storage. See Schymanski and
Or (2017), equations 1–6, https://doi.org/10.5194/hess-21-685-2017.
"""
struct SurfaceEnergy{T} <: AbstractEnergy_BalanceModel
    water_capacity::T
    initial_water::T
    heat_capacity::T
    initial_temperature::T
    ε::T
    function SurfaceEnergy(cap::T, water::T, heat::T, temperature::T, ε::T) where {T}
        all(isfinite, (cap, water, heat, temperature, ε)) && 0 <= water <= cap && heat >= 0 &&
            -80 <= temperature <= 100 && 0 < ε <= 1 ||
            throw(ArgumentError("Require finite 0 ≤ initial_water ≤ water_capacity, heat_capacity ≥ 0, initial_temperature in [-80, 100] °C and 0 < ε ≤ 1"))
        new{T}(cap, water, heat, temperature, ε)
    end
end

function SurfaceEnergy(; water_capacity, initial_water=zero(water_capacity),
    heat_capacity=zero(water_capacity), initial_temperature=nothing,
    ε=oftype(float(water_capacity), 0.955))
    if isnothing(initial_temperature)
        iszero(heat_capacity) ||
            throw(ArgumentError("Supply initial_temperature when heat_capacity is positive"))
        initial_temperature = zero(water_capacity)
    end
    p = promote(float(water_capacity), initial_water, heat_capacity, initial_temperature, ε)
    SurfaceEnergy(p...)
end

Base.eltype(::SurfaceEnergy{T}) where {T} = T
PlantSimEngine.Authoring.model_metadata(::SurfaceEnergy) = (
    hypothesis="One organ temperature governs radiation, convection and evaporation from a finite liquid film.",
    reference="Schymanski and Or (2017), Eqs. 1–6, with a finite water stock and optional heat storage. https://doi.org/10.5194/hess-21-685-2017",
    maturity=:experimental,
    validation="Conservation, wet and dry limits, CPU versus GPU checks and steady wet paper observations. Fruit temperatures and transient drying need further evaluation.",
)
PlantSimEngine.inputs_(m::SurfaceEnergy) = (
    Ra_SW_f=PlantSimEngine.Required(Real), Ri_LW_f=PlantSimEngine.Required(Real),
    Gbₕ=PlantSimEngine.Required(Real), water_input=PlantSimEngine.Default(zero(m.water_capacity)))
PlantSimEngine.environment_inputs_(::SurfaceEnergy) = (
    T=0.0, e=0.0, ρ=0.0, λ=0.0, duration=Dates.Second(1))
function PlantSimEngine.outputs_(m::SurfaceEnergy)
    z = zero(m.water_capacity)
    return (organ_temperature_C=m.initial_temperature, surface_water=m.initial_water,
        evaporation=z, runoff=z, Rn=z, H=z, λE=z, heat_storage=z)
end

function PlantSimEngine.variable_contracts_(::SurfaceEnergy)
    stock = PlantSimEngine.VariableContract(unit=:kg_water, basis=:surface_area,
        temporal=:instantaneous, aggregation=:state, extent=:intensive)
    amount = PlantSimEngine.VariableContract(unit=:kg_water, basis=:surface_area,
        temporal=:timestep, aggregation=:amount, extent=:intensive)
    conductance = PlantSimEngine.VariableContract(unit=:metre, basis=:object,
        temporal=:second, aggregation=:rate, extent=:intensive)
    temperature = PlantSimEngine.VariableContract(unit=:degree_celsius, basis=:object,
        temporal=:instantaneous, aggregation=:state, extent=:intensive)
    flux = LEAF_IRRADIANCE_CONTRACT
    return (Ra_SW_f=flux, Ri_LW_f=flux, Gbₕ=conductance, water_input=amount,
        organ_temperature_C=temperature, surface_water=stock, evaporation=amount,
        runoff=amount, Rn=flux, H=flux, λE=flux, heat_storage=flux)
end

function PlantSimEngine.output_policy(::Type{<:SurfaceEnergy})
    last = PlantSimEngine.Aggregate(PlantMeteo.LastReducer())
    mean = PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted())
    total = PlantSimEngine.Aggregate(PlantMeteo.SumReducer())
    return (organ_temperature_C=last, surface_water=last, evaporation=total,
        runoff=total, Rn=mean, H=mean, λE=mean, heat_storage=mean)
end

# Trial states are pure. A finite film bounds the latent heat inside
# the temperature solve, so drying cannot leave an unbalanced heat flux.
@inline function _surface_fluxes(ΔT, origin, p, c, context)
    T = origin + ΔT
    Tk = T - c.K₀
    Rn = p.incoming - p.emission * Tk^4
    H = p.heat_transfer * (T - p.air)
    storage = p.inertia * ΔT
    potential = p.transfer * (_leaf_esat(context, T) / Tk - p.vapour)
    evaporation = min(p.water, potential)
    latent = p.latent * evaporation
    return (; T, Rn, H, storage, evaporation, latent, residual=Rn-H-storage-latent)
end

# On the supported interval radiation, convection, heat storage and
# saturation concentration all give a monotonically decreasing residual.
function _surface_solution(p, c, context)
    # When C/Δt is large, subtracting two rounded temperatures can lose
    # most of the significant digits in the heat storage term on Float32.
    origin = iszero(p.inertia) ? zero(p.air) : p.previous
    lo = oftype(p.air, -80) - origin
    hi = oftype(p.air, 100) - origin
    for _ in 1:56
        ΔT = (lo + hi) / 2
        f = _surface_fluxes(ΔT, origin, p, c, context)
        if abs(f.residual) <= _literal(ΔT, 1e-9) || ΔT == lo || ΔT == hi
            return f
        elseif f.residual > 0
            lo = ΔT
        else
            hi = ΔT
        end
    end
    return _surface_fluxes((lo + hi) / 2, origin, p, c, context)
end

# A full Float32 film may be returned to a Float64 simulation. Accept
# exactly the rounded capacity and account for any excess in runoff.
_within_capacity(w, cap) = w <= cap
_within_capacity(w, cap::Float64) = w <= cap || w == Float32(cap)

function _valid_surface_inputs(m, s, env, dt)
    vals = (s.Ra_SW_f, s.Ri_LW_f, s.Gbₕ, s.water_input, s.surface_water,
        s.organ_temperature_C, env.T, env.e, env.ρ, env.λ, dt)
    return all(isfinite, vals) && s.Ra_SW_f >= 0 && s.Ri_LW_f >= 0 && s.Gbₕ >= 0 &&
        s.water_input >= 0 && s.surface_water >= 0 && _within_capacity(s.surface_water, m.water_capacity) &&
        -80 <= s.organ_temperature_C <= 100 && -80 <= env.T <= 100 &&
        env.e >= 0 && env.ρ > 0 && env.λ > 0 && dt > 0 &&
        isfinite(s.surface_water + s.water_input)
end

_surface_seconds(env, context) = PlantMeteo.positive_duration_seconds(env.duration)
function _surface_failure(s, context, residual)
    isnothing(residual) &&
        throw(ArgumentError("Invalid SurfaceEnergy forcing, temperature, water stock or duration"))
    throw(DomainError(residual, "No resolved surface energy balance in [-80, 100] °C"))
end

function PlantSimEngine.run!(m::SurfaceEnergy, s, env, c=PlantMeteo.Constants(), context=nothing)
    dt = _surface_seconds(env, context)
    _valid_surface_inputs(m, s, env, dt) || return _surface_failure(s, context, nothing)
    # Interception is a pulse at the start of the interval. Any initial
    # overflow drains immediately. Further drainage can come from dew.
    deposited = s.surface_water + s.water_input
    water = min(m.water_capacity, deposited)
    gbw = gbh_to_gbw(s.Gbₕ, c.Gbₕ_to_Gbₕ₂ₒ)
    transfer = iszero(m.water_capacity) ? zero(gbw) : gbw * dt * 1000 * c.Mₕ₂ₒ / c.R
    p = (incoming=s.Ra_SW_f + m.ε * s.Ri_LW_f, emission=m.ε * c.σ,
        heat_transfer=env.ρ * c.Cₚ * s.Gbₕ, air=float(env.T),
        previous=s.organ_temperature_C, inertia=m.heat_capacity / dt,
        water=water, transfer=transfer, vapour=env.e / (env.T - c.K₀), latent=env.λ / dt)
    f = _surface_solution(p, c, context)
    abs(f.residual) <= _literal(f.T, 0.01) ||
        return _surface_failure(s, context, f.residual)
    remaining = min(m.water_capacity, water - f.evaporation)
    s.organ_temperature_C = f.T
    s.surface_water = remaining
    s.evaporation = f.evaporation
    s.runoff = (deposited - water) + ((water - f.evaporation) - remaining)
    s.Rn, s.H, s.λE, s.heat_storage = f.Rn, f.H, f.latent, f.storage
    return nothing
end
