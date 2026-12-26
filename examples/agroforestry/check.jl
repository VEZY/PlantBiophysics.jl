include("stand.jl")

function check_plot(case)
    energy = stand_energy()
    for leaf in case.plot.leaves
        s = final_state(case.sim, leaf.id)
        # Exact area of the ellipse approximated by a 12-sided polygon.
        @assert isapprox(s.area, 0.75 * leaf.length * leaf.d; rtol=2e-5)
        @assert s.aPPFD >= 0 && s.Ra_SW_f >= 0 && 0 <= s.sky_fraction <= 2
        @assert 0 <= s.iter < energy.maxiter
        # The accepted state must also satisfy the temperature stopping rule.
        weather = case.plot.weather
        heat_capacity = weather.ρ * PlantMeteo.Constants().Cₚ * energy.aₛₕ * s.Gbₕ
        update = weather.T + (s.Rn - s.λE) / heat_capacity
        @assert abs(update - s.Tₗ) <= energy.ΔT + 2eps(Float32(s.Tₗ))
        @assert abs(s.Rn - s.H - s.λE) <= 1e-4
        @assert all(isfinite, values(NamedTuple{keys(PlantSimEngine.outputs_(energy))}(s)))
    end
end

function check_pair(shaded, open_sky)
    check_plot(shaded)
    check_plot(open_sky)
    @assert length(shaded.plot.leaves) == 144
    @assert length(open_sky.plot.leaves) == 48
    @assert shaded.plot.leaves[1:48] == open_sky.plot.leaves
    for (covered, exposed) in zip(shaded.summary, open_sky.summary)
        @assert covered.species === exposed.species
        @assert covered.area ≈ exposed.area
        @assert covered.aPPFD < exposed.aPPFD
    end
    return nothing
end

function compare_device(reference, candidate)
    energy = stand_energy()
    @assert candidate.batches == length(reference.plot.crowns)
    differences = NamedTuple[]
    @assert reference.plot.leaves == candidate.plot.leaves
    for leaf in reference.plot.leaves
        ref = final_state(reference.sim, leaf.id)
        got = final_state(candidate.sim, leaf.id)
        for name in keys(PlantSimEngine.outputs_(energy))
            a, b = getproperty(ref, name), getproperty(got, name)
            atol = name === :H ? 1e-3 : 3e-4
            @assert b == Float32(b)
            ok = name === :iter ? a == b : isapprox(a, b; atol, rtol=2e-4)
            # Keep both temperature criteria and report the leaf even when
            # two converged solves stop on different trials.
            if name === :Tₗ
                ok &= isapprox(a, b; atol=energy.ΔT)
            end
            ok || push!(differences, (; leaf=leaf.id, name, cpu=a, gpu=b))
        end
    end
    return differences
end

function check_stand(; driver=nothing)
    shaded = simulate_stand()
    open_sky = simulate_stand(shade=false)
    check_pair(shaded, open_sky)
    @assert shaded.batches == open_sky.batches == 0
    differences = nothing
    if !isnothing(driver)
        executor = PlantSimEngine.GPU(driver; strict=true)
        gpu_shaded = simulate_stand(; executor)
        gpu_open = simulate_stand(; shade=false, executor)
        check_pair(gpu_shaded, gpu_open)
        differences = (; shaded=compare_device(shaded, gpu_shaded),
            open_sky=compare_device(open_sky, gpu_open))
        # Report every difference before the caller asserts numerical parity.
        if !all(isempty, differences)
            @warn "CPU and GPU differ at the comparison tolerances" differences
        end
        @show gpu_shaded.batches gpu_open.batches
    end
    return (; shaded, open_sky, differences)
end
