module AgroRain

using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates
include(joinpath(@__DIR__, "..", "agroforestry", "light.jl"))

# Gross contact only. No tissue exchange, evaporation or secondary drops.
function partition(; shade=true, pixel_size=0.002, mm=1.)
    (; scene, leaves) = agro_geometry(; shade)
    model = RainInterception(scene; pixel_size, toricity=false,
        object_id=(id,node) -> leaves[node.source_owner.source_instance_id].id)
    return (; shade, pixel_size, partition(model, leaves; mm)...)
end

function partition(model::RainInterception, leaves; mm=1.)
    weather = Atmosphere(T=25., Rh=0.8, Wind=1., Precipitations=mm, duration=Minute(5))
    targets = Many(scale=:Leaf, within=SceneScope())
    canopy = CompositeModel(Object(:plot; scale=:Scene),
        (Object(l.id; parent=:plot, scale=:Leaf) for l in leaves)...;
        applications=(ModelSpec(model; on=One(scale=:Scene),
            outputs_to=(OutputTo(targets; coverage=:exact),)),),
        environment=weather)
    simulation = run!(canopy)
    plot = final_state(simulation, :plot)
    hits = map(leaves) do l
        s = final_state(simulation, l.id)
        area = model.surface_area[l.id]
        (; l.id, l.species, area, water=s.water_input, mass=area*s.water_input,
            outline=leaf_outline(l))
    end
    intercepted(species) = sum((h.mass for h in hits if h.species == species); init=0.)
    @assert sum(h.mass for h in hits) ≈ plot.intercepted_rain
    @assert plot.incident_rain ≈ plot.intercepted_rain + plot.direct_throughfall
    return (; cacao=intercepted(:cacao), coffee=intercepted(:coffee),
        overstory=intercepted(:shade), direct=plot.direct_throughfall, hits)
end

function convergence()
    rows = [partition(; shade, pixel_size) for shade in (false,true) for pixel_size in (0.008,0.004,0.002,0.001)]
    for r in rows
        println((; r.shade, r.pixel_size, r.cacao, r.coffee, r.overstory, r.direct))
    end
    return rows
end

end
