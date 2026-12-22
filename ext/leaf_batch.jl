const LeafFloat = Union{Float32,Float64}
const LeafLaw = Union{PB.Medlyn{<:LeafFloat},PB.ConstantGs{<:LeafFloat},PB.Tuzet{<:LeafFloat}}

# Monteith's two unpublished trial calls can be fused only when they use
# local, already available inputs. Delegate temporal resampling, other laws
# and nonlocal calls to the normal PlantSimEngine execution path.
function _leaf_models(row)
    photosynthesis = PSE.call_targets(row.context, :photosynthesis)
    length(photosynthesis) == 1 || return nothing
    photo = only(photosynthesis)
    photo.object_id == row.object_id && isempty(photo.temporal_inputs) || return nothing
    photo.model isa PB.Fvcb{<:LeafFloat} || return nothing
    length(photo.calls) == 1 && length(only(photo.calls)) == 1 || return nothing
    law = only(only(photo.calls))
    law.object_id == row.object_id && isempty(law.temporal_inputs) || return nothing
    law.model isa LeafLaw && isempty(law.calls) || return nothing
    return (; photo, law)
end

function _supported(row)
    row.model isa PB.Monteith{<:LeafFloat,<:Integer} || return false
    row.constants isa PM.Constants{<:LeafFloat} || return false
    models = _leaf_models(row)
    isnothing(models) && return false
    status = row.status
    # Leave dual numbers and uncertain measurements on the scalar path.
    all(x -> x isa Union{Integer,LeafFloat}, (status.Ra_SW_f, status.d, status.sky_fraction,
        models.photo.status.aPPFD)) || return false
    if models.law.model isa PB.Tuzet
        models.law.status.Ψₗ isa Union{Integer,LeafFloat} || return false
    end
    return all(name -> getproperty(row.environment, name) isa Union{Integer,LeafFloat},
        keys(PSE.environment_inputs_(row.model)))
end

function PSE.batch_available(batch::PSE.ModelBatch{<:PB.Monteith}, ::PSE.GPU)
    return Metal.functional() && all(_supported, batch)
end

function _pack(row, models)
    s = row.status
    ψ = models.law.model isa PB.Tuzet ? models.law.status.Ψₗ : nothing
    return _leaf_input(row.model, models.photo.model, models.law.model, row.environment,
        models.photo.status.aPPFD, s.Ra_SW_f, s.sky_fraction, s.d, ψ)
end

function _compute!(results, rows, indices, constants)
    # Use one concrete input layout per stomatal law, including when a
    # per-object override changes the law within this Monteith application.
    T = typeof(rows[first(indices)])
    inputs = Metal.MtlArray(T[rows[i] for i in indices])
    output = similar(inputs, Float32, (length(indices), length(LEAF_OUTPUTS)))
    device = KernelAbstractions.get_backend(inputs)
    _leaf_kernel!(device, 128)(output, inputs, constants; ndrange=length(indices))
    KernelAbstractions.synchronize(device)
    results[indices, :] = Array(output)
    return nothing
end

function PSE.run_batch!(batch::PSE.ModelBatch{<:PB.Monteith}, ::PSE.GPU)
    rows = [_pack(row, _leaf_models(row)) for row in batch]
    groups = Dict{DataType,Vector{Int}}()
    for (i, input) in enumerate(rows)
        push!(get!(Vector{Int}, groups, typeof(input)), i)
    end
    results = Matrix{Float32}(undef, length(batch), length(LEAF_OUTPUTS))
    constants = _leaf_constants(first(batch).constants)
    for indices in values(groups)
        _compute!(results, rows, indices, constants)
    end
    # Check every group before publishing any value to a live Status.
    all(isfinite, results) || throw(DomainError("Non-finite Monteith result on the GPU"))
    for (i, row) in enumerate(batch), (j, name) in enumerate(LEAF_OUTPUTS)
        value = results[i, j]
        setproperty!(row.status, name, name === :iter ? Int(value) : value)
    end
    return nothing
end
