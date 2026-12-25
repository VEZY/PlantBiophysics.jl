# Shared by the Metal checks and the portable CPU/GPU benchmark.
const CANOPY_ENERGY = Monteith(maxiter=100)
const OUTPUTS = keys(PSE.outputs_(CANOPY_ENERGY))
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
        ModelSpec(CANOPY_ENERGY; name=:crop_energy,
            on=Many(scale=:Leaf, species=(:cacao, :coffee))),
        ModelSpec(CANOPY_ENERGY; name=:shade_energy,
            on=Many(scale=:Leaf, species=:shade)),
        ModelSpec(Fvcb(α=0.24); on=Many(scale=:Leaf)),
        ModelSpec(Medlyn(0.03, 9.); name=:cacao_gs, on=Many(scale=:Leaf, species=:cacao)),
        ModelSpec(Medlyn(0.03, 12.); name=:coffee_gs, on=Many(scale=:Leaf, species=:coffee)),
        ModelSpec(ConstantGs(0., 0.15); name=:shade_gs, on=Many(scale=:Leaf, species=:shade)),
    ))
end

function check_leaf(ref, result, i, t)
    # Agreement alone would accept two exhausted solves.
    0 <= ref.iter < CANOPY_ENERGY.maxiter && 0 <= result.iter < CANOPY_ENERGY.maxiter ||
        error("Monteith failed to converge at hour $t, leaf $i (CPU $(ref.iter), GPU $(result.iter))")
    for name in OUTPUTS
        a, b = ref[name], result[name]
        # A partial scalar fallback would write Float64 values in this fixture.
        b == Float32(b) || error("Expected a GPU result for leaf $i at hour $t")
        # Near zero, H is the difference of two much larger terms. Use
        # 1 mW m⁻² for H and check energy closure separately on every leaf.
        atol = name === :H ? 1e-3 : 3e-4
        ok = name === :iter ? a == b : isapprox(a, b; atol, rtol=2e-4)
        isfinite(a) && isfinite(b) && ok ||
            error("Mismatch at hour $t, leaf $i, $name (CPU $a, GPU $b)")
    end
    return nothing
end
