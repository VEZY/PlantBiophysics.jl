@process "stomatal_dynamics" """
Time evolution of stomatal conductance towards a supplied steady-state target.
""" verbose=false

"""
    StomatalDynamics(; opening_s, closing_s, initial_gs)

Relax the stomatal CO₂ conductance of each leaf towards its current target
`Gₛ`. `opening_s` and `closing_s` are positive time constants in seconds.
`initial_gs` is the conductance before the first interval. Both the target and
the initial conductance are in mol CO₂ m⁻² s⁻¹.

Schedule this process once per weather interval. It publishes the end-of-step
conductances `Gₛ_dynamic` (CO₂) and `Gₛw_dynamic` (water vapour, stomata only).
The steady-state model keeps ownership of `Gₛ` and `Gₗw`. The two dynamic
outputs do not feed back into the steady-state carbon or energy solve.

The update integrates the first-order response in
[Liu et al. (2024), Eq. 3](https://doi.org/10.5194/bg-21-1501-2024)
exactly for a target held constant within each interval.
"""
struct StomatalDynamics{T} <: AbstractStomatal_DynamicsModel
    opening_s::T
    closing_s::T
    initial_gs::T
    function StomatalDynamics(; opening_s, closing_s, initial_gs)
        opening, closing, initial = promote(float(opening_s), float(closing_s), float(initial_gs))
        all(isfinite, (opening, closing, initial)) && opening > 0 && closing > 0 && initial >= 0 ||
            throw(ArgumentError("Require finite opening_s > 0, closing_s > 0 and initial_gs ≥ 0"))
        new{typeof(initial)}(opening, closing, initial)
    end
end

Base.eltype(::StomatalDynamics{T}) where {T} = T
PlantSimEngine.inputs_(::StomatalDynamics) = (Gₛ=PlantSimEngine.Required(Real),)
PlantSimEngine.environment_inputs_(::StomatalDynamics) = (duration=Dates.Second(1),)
PlantSimEngine.outputs_(m::StomatalDynamics) = (
    Gₛ_dynamic=m.initial_gs, Gₛw_dynamic=zero(m.initial_gs),
)
PlantSimEngine.variable_contracts_(::StomatalDynamics) = (
    Gₛ=STOMATAL_CO2_CONDUCTANCE_CONTRACT,
    Gₛ_dynamic=STOMATAL_CO2_CONDUCTANCE_CONTRACT,
    Gₛw_dynamic=LEAF_WATER_CONDUCTANCE_CONTRACT,
)
# Both endpoints use PlantSimEngine's default HoldLast policy.
PlantSimEngine.Authoring.model_metadata(::StomatalDynamics) = (
    hypothesis="Stomata relax towards a fixed target during each interval with distinct opening and closing times.",
    reference="Liu et al. (2024), Biogeosciences 21, 1501–1516, Eq. 3. https://doi.org/10.5194/bg-21-1501-2024",
    maturity=:first_order_response,
    validation="Analytical transient and scheduled composition tests. The parameters require calibration.",
)
PlantSimEngine.Authoring.parameter_metadata(::StomatalDynamics) = (
    opening_s=(description="Time constant for opening.", unit=:second),
    closing_s=(description="Time constant for closing.", unit=:second),
    initial_gs=(description="Initial stomatal conductance to CO₂.",
        unit=:mol_co2_per_m2_per_s, domain=(minimum=0,)),
)

function _check_stomatal_state(status)
    target, previous = status.Gₛ, status.Gₛ_dynamic
    isfinite(target) && target >= 0 && isfinite(previous) && previous >= 0 ||
        throw(ArgumentError("Gₛ and Gₛ_dynamic must be finite and nonnegative"))
    return nothing
end

function _stomatal_seconds(status, environment, context)
    _check_stomatal_state(status)
    hasproperty(environment, :duration) ||
        throw(ArgumentError("StomatalDynamics requires an environment duration"))
    return PlantMeteo.positive_duration_seconds(environment.duration)
end

function PlantSimEngine.run!(m::StomatalDynamics, status, environment,
    constants=PlantMeteo.Constants(), context=nothing)
    seconds = _stomatal_seconds(status, environment, context)
    target, previous = status.Gₛ, status.Gₛ_dynamic
    # Keep small opening increments and the tail of a long closure accurate.
    if target >= previous
        x = oftype(m.opening_s, seconds) / m.opening_s
        next_gs = previous + (target - previous) * (-expm1(-x))
    else
        x = oftype(m.closing_s, seconds) / m.closing_s
        next_gs = target + (previous - target) * exp(-x)
    end
    status.Gₛ_dynamic = next_gs
    status.Gₛw_dynamic = gsc_to_gsw(next_gs, constants.Gsc_to_Gsw)
    return nothing
end
