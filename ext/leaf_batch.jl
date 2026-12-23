using KernelAbstractions: @kernel, @index, @private

const LeafFloat = Union{Float32,Float64}
const LeafLaw = Union{PB.Medlyn{<:LeafFloat},PB.ConstantGs{<:LeafFloat},PB.Tuzet{<:LeafFloat}}
const EMPTY_INPUT = _leaf_values(0f0, 0f0, 0f0, 1f0, nothing)
const EMPTY_STATUS = merge(EMPTY_LEAF, EMPTY_INPUT)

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

function _buffers(backend, trees, weather)
    n = length(trees)
    # Keep logical host lengths separate from device allocation sizes.
    capacity = n + max(16, n ÷ 4)
    device(T) = PSE.gpu_vector(backend, T, capacity)
    host(T) = sizehint!(Vector{T}(undef, n), capacity)
    models = copyto!(device(eltype(trees)), 1, trees, 1, n)
    return (; trees=sizehint!(trees, capacity), models,
        rows=host(typeof(EMPTY_INPUT)), inputs=device(typeof(EMPTY_INPUT)),
        samples=host(typeof(weather)), spatial=device(typeof(weather)),
        output=device(typeof(EMPTY_LEAF)), results=host(typeof(EMPTY_LEAF)))
end

function _compute!(buffers, shared, constants)
    (; models, inputs, output) = buffers
    n = length(buffers.rows)
    copyto!(inputs, 1, buffers.rows, 1, n)
    weather = shared ? first(buffers.samples) : copyto!(buffers.spatial, 1, buffers.samples, 1, n)
    backend = KernelAbstractions.get_backend(inputs)
    _leaf_kernel!(backend, 128)(output, models, inputs, weather, constants; ndrange=n)
    KernelAbstractions.synchronize(backend)
    return copyto!(buffers.results, 1, output, 1, n)
end

# Only convert new or rebound rows. Keep no statuses or trial handles here.
function _new_groups(batch, trials, indices)
    for i in indices
        row = batch[i]
        photo, law = trials[i]
        row.model isa PB.Monteith{<:LeafFloat,<:Integer} || return nothing
        photo.model isa PB.Fvcb{<:LeafFloat} || return nothing
        law.model isa LeafLaw || return nothing
        isbits((row.model, photo.model, law.model)) || return nothing
    end
    trees = map(indices) do i
        _leaf_tree(batch[i].model, trials[i][1].model, trials[i][2].model)
    end
    if isconcretetype(eltype(trees))
        return [(; indices, trees)]
    end
    # Distinct concrete child types need separate launches.
    groups = Dict{DataType,Vector{Int}}()
    for (i, tree) in enumerate(trees)
        push!(get!(Vector{Int}, groups, typeof(tree)), i)
    end
    return [(indices=indices[rows], trees=T[trees[i] for i in rows]) for (T, rows) in groups]
end

function _workspace(backend, batch, trials, weather)
    groups = _new_groups(batch, trials, collect(eachindex(batch)))
    isnothing(groups) && return nothing
    return [(indices=g.indices, buffers=_buffers(backend, g.trees, weather)) for g in groups]
end

# indices maps a physical slot to the current logical row. A deletion makes
# a hole, which can be filled from the tail without shifting the other trees.
function _update_group!(backend, group, current, fresh, weather)
    (; indices, buffers) = group
    trees = buffers.trees
    tail = length(indices)
    for p in eachindex(indices)
        indices[p] = current[indices[p]]
    end
    n = count(!iszero, indices) + (isnothing(fresh) ? 0 : length(fresh.indices))
    iszero(n) && return nothing
    resize!(trees, max(tail, n))
    resize!(indices, max(tail, n))
    changed = Int[]
    next = 1
    for p in 1:n
        p <= tail && !iszero(indices[p]) && continue
        while tail > n && iszero(indices[tail])
            tail -= 1
        end
        if tail > n
            indices[p], trees[p] = indices[tail], trees[tail]
            tail -= 1
        else
            indices[p], trees[p] = fresh.indices[next], fresh.trees[next]
            next += 1
        end
        push!(changed, p)
    end
    resize!(indices, n)
    resize!(trees, n)
    n > length(buffers.models) && return (; indices, buffers=_buffers(backend, trees, weather))
    resize!(buffers.rows, n)
    resize!(buffers.samples, n)
    resize!(buffers.results, n)
    # Transfer consecutive edits (typically an appended suffix) in one copy.
    i = 1
    while i <= length(changed)
        start = stop = changed[i]
        while i < length(changed) && changed[i + 1] == stop + 1
            stop += 1
            i += 1
        end
        copyto!(buffers.models, start, trees, start, stop - start + 1)
        i += 1
    end
    return group
end

function _refresh_workspace(backend, previous, sources, batch, trials, weather)
    isnothing(previous) && return _workspace(backend, batch, trials, weather)
    rows = findall(iszero, sources)
    additions = isempty(rows) ? () : _new_groups(batch, trials, rows)
    isnothing(additions) && return nothing
    current = zeros(Int, sum(g -> length(g.indices), previous))
    for (i, old) in enumerate(sources)
        iszero(old) || (current[old] = i)
    end
    pending = Dict{DataType,Any}(eltype(g.trees) => g for g in additions)
    groups = NamedTuple[]
    for group in previous
        fresh = pop!(pending, eltype(group.buffers.trees), nothing)
        updated = _update_group!(backend, group, current, fresh, weather)
        isnothing(updated) || push!(groups, updated)
    end
    for g in values(pending)
        push!(groups, (indices=g.indices, buffers=_buffers(backend, g.trees, weather)))
    end
    return length(groups) == 1 ? [only(groups)] : groups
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

function PSE.run_batch!(batch::PSE.ModelBatch{<:PB.Monteith},
    executor::PSE.GPU{<:KernelAbstractions.Backend})
    backend = executor.backend
    first(batch).constants isa PM.Constants{<:LeafFloat} || return PSE.BatchUnavailable()
    trials = PSE.local_trials(batch, (:photosynthesis, :stomatal_conductance))
    isnothing(trials) && return PSE.BatchUnavailable()
    common = _sample(first(batch))
    isnothing(common) && return PSE.BatchUnavailable()
    update = (previous, sources) -> _refresh_workspace(backend, previous, sources, batch, trials, common)
    groups = PSE.batch_workspace!(batch, PSE.gpu_device_key(backend); update) do
        _workspace(backend, batch, trials, common)
    end
    isnothing(groups) && return PSE.BatchUnavailable()
    return _run_groups!(groups, batch, trials, common, _leaf_constants(first(batch).constants))
end

function _run_groups!(groups, batch, trials, common, constants)
    # Decide fallback for the entire invocation before launching the first group.
    shared = map(group -> _pack!(group, batch, trials, common), groups)
    any(isnothing, shared) && return PSE.BatchUnavailable()
    for (group, uniform) in zip(groups, shared)
        _compute_and_validate!(group, batch, uniform, constants)
    end
    PSE.record_trials!(trials)
    for group in groups
        _write_results!(batch, group.indices, group.buffers.results)
    end
    return nothing
end

function _compute_and_validate!(group, batch, uniform, constants)
    results = _compute!(group.buffers, uniform, constants)
    for (i, result) in zip(group.indices, results)
        all(isfinite, values(result)) || throw(DomainError(batch[i].object_id,
            "Non-finite Monteith result on the GPU"))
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
