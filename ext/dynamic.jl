_leaf_model(m::PB.CAMCarbonBalance{<:LeafFloat}) =
    PB.CAMCarbonBalance(capacity=_leaf_float(m.capacity), initial=_leaf_float(m.initial))
_leaf_model(m::PB.StomatalDynamics{<:LeafFloat}) =
    PB.StomatalDynamics(opening_s=_leaf_float(m.opening_s), closing_s=_leaf_float(m.closing_s),
        initial_gs=_leaf_float(m.initial_gs))

# Each launch starts from the previous accepted state of this object.
# Validate the original values so a negative rate cannot round to zero.
function _leaf_inputs(m::PB.CAMCarbonBalance, s)
    fields = _project_fields(s, (:cam_fixation, :cam_release, :A_sc, :R_dv, :malate))
    isnothing(fields) && return nothing
    PB._check_cam_state(m.capacity, s)
    return fields
end
function _leaf_inputs(::PB.StomatalDynamics, s)
    fields = _project_fields(s, (:Gₛ, :Gₛ_dynamic))
    isnothing(fields) && return nothing
    PB._check_stomatal_state(s)
    return fields
end

function _sample_model(::Union{PB.CAMCarbonBalance,PB.StomatalDynamics}, env)
    dt = _leaf_float(PM.positive_duration_seconds(env.duration))
    dt > 0 || throw(ArgumentError("Duration must remain positive in Float32"))
    return (duration=dt,)
end

# Duration and state were checked before launch. The batch validator checks
# every output for overflow before PlantSimEngine publishes any row.
PB._cam_seconds(m, status, env, ::PSE.KernelContext) = env.duration
PB._stomatal_seconds(status, env, ::PSE.KernelContext) = env.duration
PB._check_cam_fluxes(uptake, gain, ::PSE.KernelContext) = nothing
