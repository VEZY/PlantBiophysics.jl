function _sample(row)
    names = keys(PSE.environment_inputs_(row.model))
    all(ntuple(Val(length(names))) do i
        getproperty(row.environment, names[i]) isa Union{Integer,LeafFloat}
    end) || return nothing
    return _leaf_weather(row.environment)
end

function _validate_leaf(result, object_id)
    all(isfinite, values(result)) || throw(DomainError(object_id,
        "Non-finite Monteith result on the GPU"))
    return nothing
end

function PSE.run_batch!(batch::PSE.ModelBatch{<:PB.Monteith},
    executor::PSE.GPU{<:KernelAbstractions.Backend})
    constants = first(batch).constants
    constants isa PM.Constants{<:LeafFloat} || return PSE.BatchUnavailable()
    return PSE.run_kernel_batch!(batch, executor.backend;
        model=_leaf_model, inputs=_leaf_inputs, environment=_sample,
        constants=_leaf_constants(constants), outputs=EMPTY_LEAF, validate=_validate_leaf)
end
