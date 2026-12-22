const LeafFloat = Union{Float32,Float64}
const LeafLaw = Union{PB.Medlyn{<:LeafFloat},PB.ConstantGs{<:LeafFloat},PB.Tuzet{<:LeafFloat}}

# Monteith's two unpublished trial calls can be fused only when they use
# local, already available inputs. Delegate temporal resampling, other laws
# and nonlocal calls to the normal PlantSimEngine execution path.
function _leaf_models(row)
    photo = PSE.local_trial(row.context, :photosynthesis)
    isnothing(photo) && return nothing
    photo.model isa PB.Fvcb{<:LeafFloat} || return nothing
    law = PSE.local_trial(photo, :stomatal_conductance)
    isnothing(law) && return nothing
    law.model isa LeafLaw || return nothing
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
    # A homogeneous vector gives the compiler the concrete child model types.
    T = typeof(rows[first(indices)])
    inputs = Metal.MtlArray(T[rows[i] for i in indices])
    output = similar(inputs, typeof(EMPTY_LEAF))
    PSE.run_kernel!(output, inputs, constants, Val(LEAF_OUTPUTS))
    results[indices] = Array(output)
    return nothing
end

function PSE.run_batch!(batch::PSE.ModelBatch{<:PB.Monteith}, ::PSE.GPU)
    trials = map(_leaf_models, batch)
    rows = map(_pack, batch, trials)
    groups = Dict{DataType,Vector{Int}}()
    for (i, input) in enumerate(rows)
        push!(get!(Vector{Int}, groups, typeof(input)), i)
    end
    results = Vector{typeof(EMPTY_LEAF)}(undef, length(batch))
    constants = _leaf_constants(first(batch).constants)
    for indices in values(groups)
        _compute!(results, rows, indices, constants)
    end
    # Validate all rows before mutating stamps or publishing any value.
    for (i, result) in enumerate(results)
        all(isfinite, values(result)) || throw(DomainError(batch[i].object_id,
            "Non-finite Monteith result on the GPU"))
    end
    for (row, trial, result) in zip(batch, trials, results)
        PSE.record_trial!(trial.photo)
        PSE.record_trial!(trial.law)
        for name in LEAF_OUTPUTS
            setproperty!(row.status, name, getproperty(result, name))
        end
    end
    return nothing
end
