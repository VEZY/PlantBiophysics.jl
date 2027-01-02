# Only opt in concrete, local processes. Whole-plant hydraulics reduces over
# descendants and publishes accepted calls, neither of which is a local trial.
const Stomata = Union{PB.Medlyn,PB.Tuzet,PB.ConstantGs,PB.CuticularConductance}
const Transport = Union{PB.FvcbMarquez,PB.FvcbRectangularMarquez,
    PB.JohnsonBerry,PB.JohnsonBerryThermal}
const Photosynthesis = Union{PB.Fvcb,PB.FvcbIter,PB.FvcbRaw,PB.C4,PB.C4Raw,
    PB.ConstantA,PB.ConstantAGs,Transport}
const Radiation = Union{PB.Beer,PB.BeerShortwave,PB.ConstantAbsorption,
    PB.GroundToMeanLeafPPFD,PB.GroundToMeanLeafShortwave}
const DeviceProcess = Union{PB.Monteith,Photosynthesis,Stomata,Radiation,
    PB.Q10MaintenanceRespiration,PB.SurfaceEnergy,PB.SteadyLeafEnergy,
    PB.Buckley,PB.StomatalDynamics,PB.CAMCarbonBalance}

_sample_model(m, env) = _project_fields(env, keys(PSE.environment_inputs_(m)))
function _sample_model(m::PB.Monteith, env)
    fields = _project_fields(env, keys(PSE.environment_inputs_(m)))
    isnothing(fields) && return nothing
    fields.Wind >= 0 || throw(DomainError(env.Wind, "Wind speed must be nonnegative"))
    return fields
end
_sample(row) = _sample_model(row.model, row.environment)

function _validate_leaf(result, object_id)
    all(isfinite, values(result)) || throw(DomainError(object_id,
        "Invalid or non-finite device result for this object"))
    return nothing
end

function PSE.run_batch!(batch::PSE.ModelBatch{<:DeviceProcess},
    executor::PSE.GPU{<:KernelAbstractions.Backend})
    constants = first(batch).constants
    constants isa PM.Constants{<:LeafFloat} || return PSE.BatchUnavailable()
    root = first(batch).model
    return PSE.run_kernel_batch!(batch, executor.backend;
        model=_leaf_model, inputs=_inputs_for(root), environment=_sample,
        constants=_leaf_constants(constants), outputs=_device_outputs(root), validate=_validate_leaf)
end
