using PlantBiophysics, PlantSimEngine
include("light.jl")

# Illustrative physiology. The two crops share the same model types but
# have different parameters. The overstory uses a different call tree.
function physiology(species)
    if species === :cacao
        return Fvcb(α=0.24, VcMaxRef=60.0, JMaxRef=105.0), Medlyn(0.03, 9.0)
    elseif species === :coffee
        return Fvcb(α=0.24, VcMaxRef=70.0, JMaxRef=115.0), Medlyn(0.03, 12.0)
    elseif species === :shade
        base = Fvcb(α=0.24, VcMaxRef=85.0, JMaxRef=140.0)
        stomata = Tuzet(0.03, 12.0, -1.5, 2.0, 30.0)
        return JohnsonBerry(; base, gm=0.3), CuticularConductance(stomata; gcw=0.004)
    end
    error("Unknown species $species")
end

# The templates and the convergence checks use the same solver settings.
stand_energy() = Monteith(maxiter=100)

function plant(species, leaves)
    photo, stomata = physiology(species)
    organs = Many(scale=:Leaf)
    template = CompositeModelTemplate((
        ModelSpec(stand_energy(); name=:energy_balance, on=organs),
        ModelSpec(photo; name=:photosynthesis, on=organs),
        ModelSpec(stomata; name=:stomatal_conductance, on=organs),
    ))
    # Tuzet uses an imposed leaf water potential in MPa.
    objects = [Object(l.id; scale=:Leaf, parent=species, species,
        status=Status(d=l.d, Ψₗ=-1.0)) for l in leaves if l.species === species]
    return ObjectInstance(species, template;
        root=Object(species; scale=:Plant, parent=:scene, species), objects)
end

function stand(; shade=true)
    light = agro_light(; shade)
    plants = [plant(c.species, light.leaves) for c in light.crowns]
    model = CompositeModel(Object(:scene; scale=:Scene), plants...;
        environment=light.weather, applications=(light.application,))
    return (; model, leaves=light.leaves, crowns=light.crowns, weather=light.weather)
end

function summarize_stand(plot, sim)
    return map(plot.crowns) do crown
        states = [final_state(sim, l.id) for l in plot.leaves if l.species === crown.species]
        area = sum(s.area for s in states)
        # Intensive values are leaf-area weighted. Whole-crown net assimilation
        # is the integral over the simulated leaves, in µmol CO₂/s.
        weighted(name) = sum(s.area * getproperty(s, name) for s in states) / area
        (; species=crown.species, leaves=length(states), area,
            aPPFD=weighted(:aPPFD), Tₗ=weighted(:Tₗ), A=weighted(:A),
            net_CO₂=weighted(:A) * area)
    end
end

function simulate_stand(; shade=true, executor=nothing)
    plot = stand(; shade)
    sim = run!(plot.model; executor, performance=true)
    summary = summarize_stand(plot, sim)
    batches = get(PlantSimEngine.Advanced.runtime_performance(sim).counts,
        :scheduled_gpu_batches, 0)
    return (; plot, sim, summary, batches)
end
