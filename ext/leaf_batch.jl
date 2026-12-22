using KernelAbstractions: @kernel, @index, @private

const LeafFloat = Union{Float32,Float64}
const LeafLaw = Union{PB.Medlyn{<:LeafFloat},PB.ConstantGs{<:LeafFloat},PB.Tuzet{<:LeafFloat}}
const EMPTY_INPUT = _leaf_values(0f0, 0f0, 0f0, 1f0, nothing)
const EMPTY_STATUS = merge(EMPTY_LEAF, EMPTY_INPUT)

PSE.batch_available(::PSE.ModelBatch{<:PB.Monteith}, ::PSE.GPU) = Metal.functional()

# Read the current sample even when the previous step had common weather.
@inline _weather_at(weather::NamedTuple, i) = weather
@inline _weather_at(weather, i) = @inbounds weather[i]

@kernel function _leaf_kernel!(outputs, models, inputs, weather, constants)
    storage = @private typeof(EMPTY_STATUS) (1,)
    i = @index(Global, Linear)
    @inbounds begin
        status = merge(EMPTY_LEAF, inputs[i])
        outputs[i] = PSE.kernel_step!(storage, models[i], status, _weather_at(weather, i),
            constants, Val(LEAF_OUTPUTS))
    end
end

function _buffers(trees, weather)
    n = length(trees)
    device(T) = Metal.MtlVector{T,Metal.SharedStorage}(undef, n)
    models = copyto!(device(eltype(trees)), trees)
    return (; models, rows=Vector{typeof(EMPTY_INPUT)}(undef, n), inputs=device(typeof(EMPTY_INPUT)),
        samples=Vector{typeof(weather)}(undef, n), spatial=device(typeof(weather)),
        output=device(typeof(EMPTY_LEAF)), results=Vector{typeof(EMPTY_LEAF)}(undef, n))
end

function _compute!(buffers, shared, constants)
    (; models, inputs, output) = buffers
    copyto!(inputs, buffers.rows)
    weather = shared ? first(buffers.samples) : copyto!(buffers.spatial, buffers.samples)
    backend = KernelAbstractions.get_backend(inputs)
    _leaf_kernel!(backend, 128)(output, models, inputs, weather, constants; ndrange=length(inputs))
    KernelAbstractions.synchronize(backend)
    return copyto!(buffers.results, output)
end

# The engine invalidates the workspace with the scheduled plan. Store only
# immutable converted parameters and numeric buffers, never a status or trial.
function _workspace(batch, trials, weather)
    for (row, (photo, law)) in zip(batch, trials)
        row.model isa PB.Monteith{<:LeafFloat,<:Integer} || return nothing
        photo.model isa PB.Fvcb{<:LeafFloat} || return nothing
        law.model isa LeafLaw || return nothing
        isbits((row.model, photo.model, law.model)) || return nothing
    end
    trees = map((row, path) -> _leaf_tree(row.model, path[1].model, path[2].model), batch, trials)
    if isconcretetype(eltype(trees))
        return [(indices=eachindex(batch), buffers=_buffers(trees, weather))]
    end
    # Different concrete child types require separate launches. Keep the
    # original indices for validation and write-back in application order.
    groups = Dict{DataType,Vector{Int}}()
    for (i, tree) in enumerate(trees)
        push!(get!(Vector{Int}, groups, typeof(tree)), i)
    end
    return [(; indices, buffers=_buffers(T[trees[i] for i in indices], weather))
        for (T, indices) in groups]
end

function _sample(row)
    names = keys(PSE.environment_inputs_(row.model))
    all(ntuple(Val(length(names))) do i
        getproperty(row.environment, names[i]) isa Union{Integer,LeafFloat}
    end) || return nothing
    return _leaf_weather(row.environment)
end

function _pack!(group, batch, trials, common)
    (; indices, buffers) = group
    shared = true
    buffers.samples[1] = common
    env = first(batch).environment
    @inbounds for (j, i) in enumerate(indices)
        row = batch[i]
        photo, law = trials[i]
        s = row.status
        ψ = law.model isa PB.Tuzet ? law.status.Ψₗ : 0f0
        values = (photo.status.aPPFD, s.Ra_SW_f, s.sky_fraction, s.d, ψ)
        # Keep uncertain measurements and dual numbers on the scalar path.
        all(x -> x isa Union{Integer,LeafFloat}, values) || return nothing
        buffers.rows[j] = @inline _leaf_values(values...)
        if row.environment !== env
            # Only materialize the weather column when samples diverge.
            if shared
                fill!(buffers.samples, common)
                shared = false
            end
            weather = _sample(row)
            isnothing(weather) && return nothing
            buffers.samples[j] = weather
        end
    end
    return shared
end

function PSE.run_batch!(batch::PSE.ModelBatch{<:PB.Monteith}, ::PSE.GPU)
    first(batch).constants isa PM.Constants{<:LeafFloat} || return PSE.BatchUnavailable()
    trials = PSE.local_trials(batch, (:photosynthesis, :stomatal_conductance))
    isnothing(trials) && return PSE.BatchUnavailable()
    common = _sample(first(batch))
    isnothing(common) && return PSE.BatchUnavailable()
    groups = PSE.batch_workspace!(batch, (:metal, Metal.device(), eltype(trials))) do
        _workspace(batch, trials, common)
    end
    isnothing(groups) && return PSE.BatchUnavailable()
    return _run_groups!(groups, batch, trials, common, _leaf_constants(first(batch).constants))
end

function _run_groups!(groups, batch, trials, common, constants)
    # Decide fallback for the entire invocation before launching the first group.
    shared = map(group -> _pack!(group, batch, trials, common), groups)
    any(isnothing, shared) && return PSE.BatchUnavailable()
    for (group, uniform) in zip(groups, shared)
        results = _compute!(group.buffers, uniform, constants)
        for (i, result) in zip(group.indices, results)
            all(isfinite, values(result)) || throw(DomainError(batch[i].object_id,
                "Non-finite Monteith result on the GPU"))
        end
    end
    PSE.record_trials!(trials)
    for group in groups
        _write_results!(batch, group.indices, group.buffers.results)
    end
    return nothing
end

function _write_results!(batch, indices, results)
    for (i, result) in zip(indices, results)
        status = batch[i].status
        ntuple(Val(length(LEAF_OUTPUTS))) do j
            setproperty!(status, LEAF_OUTPUTS[j], getfield(result, j))
            nothing
        end
    end
    return nothing
end
