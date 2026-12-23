module AgroforestryTiming

using Dates, PlantBiophysics, PlantMeteo, PlantSimEngine
import KernelAbstractions, Metal

const PSE = PlantSimEngine
const OUTPUTS = keys(PSE.outputs_(Monteith()))
const SPECIES = (:cacao, :coffee, :shade)
const PAR = (0., 120., 340., 210.) # incident PAR in W m⁻² of leaf surface

# ConstantAbsorption supplies the same forcing cycle on either executor.
function weather(cycles)
    rows = map(1:(cycles * length(PAR))) do t
        par = PAR[mod1(t, length(PAR))]
        Atmosphere(date=DateTime(2026, 1, 1) + Hour(t - 1), duration=Hour(1),
            T=22. + 0.015par, Rh=0.78 - 0.0004par, Wind=1.5, P=101.3,
            Ri_PAR_f=par, Ri_NIR_f=1.1par)
    end
    return Weather(rows)
end

# Synthetic species assignments and parameters, without geometrical shading.
function scene(n, cycles)
    n >= 3 || throw(ArgumentError("Use at least one leaf per species"))
    objects = Object[Object(0; scale=:Scene)]
    # Interleave the three species. A plant carries at most 256 leaves.
    block = length(SPECIES) * 256
    for i in 1:n
        slot = mod1(i, length(SPECIES))
        species = SPECIES[slot]
        plant = -(length(SPECIES) * div(i - 1, block) + slot)
        if mod1(i, block) <= length(SPECIES)
            push!(objects, Object(plant; scale=:Plant, species, parent=0))
        end
        push!(objects, Object(i; scale=:Leaf, species, parent=plant,
            status=Status(d=0.03, sky_fraction=iseven(i) ? 0.6 : 0.8)))
    end
    # Registration consumes the list from the end. Visit each parent first.
    reverse!(objects)
    return CompositeModel(objects...; environment=weather(cycles), applications=(
        ModelSpec(ConstantAbsorption(0.8, 0.2); on=Many(scale=:Leaf)),
        # Select leaves with a common call tree in each application. Their
        # object IDs stay interleaved, including within the Medlyn batch.
        ModelSpec(Monteith(maxiter=100); name=:crop_energy,
            on=Many(scale=:Leaf, species=(:cacao, :coffee))),
        ModelSpec(Monteith(maxiter=100); name=:shade_energy,
            on=Many(scale=:Leaf, species=:shade)),
        ModelSpec(Fvcb(α=0.24); on=Many(scale=:Leaf)),
        ModelSpec(Medlyn(0.03, 9.); name=:cacao_gs, on=Many(scale=:Leaf, species=:cacao)),
        ModelSpec(Medlyn(0.03, 12.); name=:coffee_gs, on=Many(scale=:Leaf, species=:coffee)),
        ModelSpec(ConstantGs(0., 0.15); name=:shade_gs, on=Many(scale=:Leaf, species=:shade)),
    ))
end

function sample_cycle(model, n, repeats, executor)
    steps = length(PAR)
    sim = run!(model; steps=0, executor)
    continue!(sim; steps) # warm the same code used by each sample
    GC.gc()
    samples = map(1:repeats) do _
        sample = @timed continue!(sim; steps)
        (; ms=1000 * sample.time / steps, bytes=sample.bytes / steps)
    end
    # Keep compact snapshots for just one full cycle, outside the timer.
    states = map(1:steps) do t
        continue!(sim; steps=1)
        # Two products and one sum in device precision. A zero flux must
        # still be exactly zero. Check all leaves, including both cohorts.
        rtol = isnothing(executor) ? 3eps(Float64) : 3eps(Float32)
        for i in 1:n
            s = final_state(sim, i)
            @assert isapprox(s.Ra_SW_f, (0.8 + 0.2 * 1.1) * PAR[t]; rtol)
            @assert isapprox(s.aPPFD, 0.8 * PAR[t] * PlantMeteo.Constants().J_to_umol; rtol)
        end
        [NamedTuple{OUTPUTS}(final_state(sim, i)) for i in 1:n]
    end
    median_of(field) = sort!(getproperty.(samples, field))[cld(repeats, 2)]
    return (; ms=median_of(:ms), bytes=median_of(:bytes), states)
end

"""
    AgroforestryTiming.measure(n; repeats=5)

Median milliseconds and Julia heap bytes allocated per warm step. Each sample
advances four hours with the same weather cycle. Check all Monteith
outputs at each hour on every leaf. Run e.g. `measure(12; repeats=1)`
before `map(measure, (10_000, 100_000))` on a machine with enough memory.
"""
function measure(n; repeats=5)
    Metal.functional() || error("A functional Metal device is required")
    isodd(repeats) && repeats > 0 || throw(ArgumentError("Use a positive odd repeat count"))
    cpu = sample_cycle(scene(n, repeats + 2), n, repeats, nothing)
    GC.gc()
    model = scene(n, repeats + 2)
    gpu = sample_cycle(model, n, repeats, PSE.GPU(strict=true))
    max_H_error = max_A_error = max_residual = 0.0
    for t in eachindex(PAR), i in 1:n
        ref, result = cpu.states[t][i], gpu.states[t][i]
        max_H_error = max(max_H_error, abs(ref.H - result.H))
        max_A_error = max(max_A_error, abs(ref.A - result.A))
        max_residual = max(max_residual, abs(result.Rn - result.H - result.λE))
        check_leaf(ref, result, i, t)
    end
    @assert max_residual <= 1e-4 # W m⁻²
    # Keep the instrumented run separate so per-target clocks never bias timing.
    GC.gc()
    check = run!(model; steps=length(PAR), executor=PSE.GPU(strict=true), performance=true)
    batches = get(PSE.Advanced.runtime_performance(check).counts, :scheduled_gpu_batches, 0)
    # One radiation batch followed by a crop and a shade energy batch.
    @assert batches == 3 * length(PAR)
    return (; n, cpu_ms=cpu.ms, gpu_ms=gpu.ms, speedup=cpu.ms / gpu.ms,
        cpu_bytes=cpu.bytes, gpu_bytes=gpu.bytes,
        checked_values=n * length(PAR) * length(OUTPUTS), gpu_batches=batches,
        max_A_error, max_H_error, max_residual)
end

"""
    AgroforestryTiming.growth(n; repeats=7, executor=PSE.GPU())

Time the next step after registering or removing cacao organs. Each case
uses four hours of the same weather cycle. Report medians in milliseconds
at hours two and four, including the refresh and excluding the edits.
"""
function growth(n; repeats=7, executor=PSE.GPU())
    isodd(repeats) && repeats > 0 || throw(ArgumentError("Use a positive odd repeat count"))
    lengths = (0, 1, 1, 100)
    sim = run!(scene(n, 1 + length(lengths) * (repeats + 1)); steps=4, executor)
    elapsed = Array{Float64}(undef, repeats + 1, length(lengths), 2)
    start = n + 1
    for sample in 1:(repeats + 1)
        for (case, count) in pairs(lengths)
            ids = start:(start + count - 1)
            start += count
            continue!(sim)
            for id in ids
                organ = case == 2 ? Object(id; scale=:Branch, parent=-1, species=:cacao) :
                    Object(id; scale=:Leaf, parent=-1, species=:cacao,
                        status=Status(d=0.03, sky_fraction=0.8))
                register_object!(sim.model, organ)
            end
            elapsed[sample, case, 1] = @elapsed continue!(sim)
            if case >= 3
                @assert isapprox(final_state(sim, first(ids)).A, final_state(sim, 1).A; atol=1e-4)
            end
            continue!(sim)
            for id in ids
                remove_object!(sim.model, id)
            end
            elapsed[sample, case, 2] = @elapsed continue!(sim)
        end
        sample == 1 && GC.gc()
    end
    median_ms(i, j) = 1000 * sort!(elapsed[2:end, i, j])[cld(repeats, 2)]
    cases = (:unchanged, :branch, :leaf, :hundred_leaves)
    return [(; case=cases[i], after_add_ms=median_ms(i, 1), after_remove_ms=median_ms(i, 2))
            for i in eachindex(cases)]
end

function check_leaf(ref, result, i, t)
    for name in OUTPUTS
        a, b = ref[name], result[name]
        # A partial scalar fallback would write Float64 values in this fixture.
        b == Float32(b) || error("Expected a Metal result for leaf $i at hour $t")
        # Near zero, H is the difference of two much larger terms. Use
        # 1 mW m⁻² for H and check energy closure separately on every leaf.
        atol = name === :H ? 1e-3 : 3e-4
        ok = name === :iter ? a == b : isapprox(a, b; atol, rtol=2e-4)
        isfinite(a) && isfinite(b) && ok ||
            error("Mismatch at hour $t, leaf $i, $name (CPU $a, Metal $b)")
    end
    return nothing
end

end
