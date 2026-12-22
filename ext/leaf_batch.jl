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

function _eligible_trial(row)
    row.model isa PB.Monteith{<:LeafFloat,<:Integer} || return nothing
    row.constants isa PM.Constants{<:LeafFloat} || return nothing
    models = _leaf_models(row)
    isnothing(models) && return nothing
    status = row.status
    # Leave dual numbers and uncertain measurements on the scalar path.
    all(x -> x isa Union{Integer,LeafFloat}, (status.Ra_SW_f, status.d, status.sky_fraction,
        models.photo.status.aPPFD)) || return nothing
    if models.law.model isa PB.Tuzet
        models.law.status.Ψₗ isa Union{Integer,LeafFloat} || return nothing
    end
    # Constant property names let Julia specialize reads on the sampled schema.
    names = keys(PSE.environment_inputs_(row.model))
    all(ntuple(Val(length(names))) do i
        getproperty(row.environment, names[i]) isa Union{Integer,LeafFloat}
    end) || return nothing
    return models
end

function PSE.batch_available(batch::PSE.ModelBatch{<:PB.Monteith}, ::PSE.GPU)
    return Metal.functional()
end

_parameters(row, models) = (row.model, models.photo.model, models.law.model)

function _pack(row, models, tree=_leaf_tree(_parameters(row, models)...))
    s = row.status
    ψ = models.law.model isa PB.Tuzet ? models.law.status.Ψₗ : nothing
    return _leaf_input(tree, row.environment,
        models.photo.status.aPPFD, s.Ra_SW_f, s.sky_fraction, s.d, ψ)
end

function _buffers(T, n)
    inputs = Metal.MtlVector{T,Metal.SharedStorage}(undef, n)
    output = similar(inputs, typeof(EMPTY_LEAF))
    results = Vector{typeof(EMPTY_LEAF)}(undef, n)
    return (; inputs, output, results)
end

function _compute!(buffers, rows, constants)
    copyto!(buffers.inputs, rows)
    PSE.run_kernel!(buffers.output, buffers.inputs, constants, Val(LEAF_OUTPUTS))
    return copyto!(buffers.results, buffers.output)
end

# Only immutable parameter values and packed arrays outlive the invocation.
# An override or a different occupant of a slot must never inherit its tree.
function _workspace(batch, trials)
    parameters = map(_parameters, batch, trials)
    rows = map(_pack, batch, trials)
    return (; parameters, rows, buffers=_buffers(eltype(rows), length(rows)))
end

function _run_shared!(workspace, batch, trials, constants)
    (; parameters, rows, buffers) = workspace
    for i in eachindex(batch)
        p = _parameters(batch[i], trials[i])
        unchanged = p === parameters[i]
        tree = unchanged ? rows[i].model : _leaf_tree(p...)
        rows[i] = _pack(batch[i], trials[i], tree)
        unchanged || (parameters[i] = p)
    end
    return _compute!(buffers, rows, constants)
end

function _compute_leaves(batch, trials, constants)
    if isconcretetype(eltype(trials)) && isbits(_parameters(first(batch), first(trials)))
        key = (:metal, Metal.device(), eltype(trials))
        workspace = PSE.batch_workspace!(batch, key) do
            _workspace(batch, trials)
        end
        return _run_shared!(workspace, batch, trials, constants)
    end
    rows = map(_pack, batch, trials)
    # A heterogeneous set of trials still needs one launch per concrete tree.
    groups = Dict{DataType,Vector{Int}}()
    for (i, input) in enumerate(rows)
        push!(get!(Vector{Int}, groups, typeof(input)), i)
    end
    results = Vector{typeof(EMPTY_LEAF)}(undef, length(batch))
    for (U, indices) in groups
        inputs = U[rows[i] for i in indices]
        results[indices] = _compute!(_buffers(U, length(indices)), inputs, constants)
    end
    return results
end

function PSE.run_batch!(batch::PSE.ModelBatch{<:PB.Monteith}, ::PSE.GPU)
    # Resolve each local call once. These views expire with this invocation.
    trials = map(_eligible_trial, batch)
    any(isnothing, trials) && return PSE.BatchUnavailable()
    results = _compute_leaves(batch, trials, _leaf_constants(first(batch).constants))
    _write_results!(batch, trials, results)
end

function _write_results!(batch, trials, results)
    # Validate all rows before mutating stamps or publishing any value.
    for (i, result) in enumerate(results)
        all(isfinite, values(result)) || throw(DomainError(batch[i].object_id,
            "Non-finite Monteith result on the GPU"))
    end
    for (row, trial, result) in zip(batch, trials, results)
        PSE.record_trial!(trial.photo)
        PSE.record_trial!(trial.law)
        # Keep each destination and its conversion (including iter) statically known.
        ntuple(Val(length(LEAF_OUTPUTS))) do i
            setproperty!(row.status, LEAF_OUTPUTS[i], getfield(result, i))
            nothing
        end
    end
    return nothing
end
