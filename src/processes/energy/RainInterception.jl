@process "rain_interception" """
Partition vertical rainfall among exposed organs and gaps at the scene scale.
""" verbose=false

# Use the same keys as Object and the distributed output targets.
_rain_id(id) = PlantSimEngine.ObjectId(id).value

# Sum once, when preparing the scene. A naive reduction over a Dict can
# lose enough precision to reject a fully covered plot with many organs.
function _covered_area(areas::AbstractDict{K,T}) where {K,T}
    total = correction = zero(T)
    for area in values(areas)
        adjusted = area - correction
        updated = total + adjusted
        correction = (updated - total) - adjusted
        total = updated
    end
    return total
end

"""
    RainInterception(; plot_area, rain_area, surface_area)
    RainInterception(scene; pixel_size, toricity=true, object_id=(id, node) -> id)
    RainInterception(light; pixel_size=light.options.pixel_size,
        toricity=light.options.toricity, object_id=(id, node) -> id)

Distribute the precipitation of one weather interval to the first surfaces
hit by vertical drops. Supply horizontal plot area (m²) and two dictionaries
keyed by PlantSimEngine object ID. `rain_area` is the horizontal area visible
from above after occlusion. `surface_area` is the area over which that water
is spread. Include fully sheltered objects with zero visible area. The
constructor copies both area maps and normalizes string IDs to symbols
as in PlantSimEngine. Treat the stored maps as read-only.

With ArchimedLight 0.5, pass a PlantGeom scene in metres or a
`LightSimulation`. The latter reuses a compatible vertical projection when
ArchimedLight provides `zenith_areas`. Otherwise it projects the plot once.
Map geometric nodes to objects with `object_id`. Return `nothing` for ground.
The model stores a snapshot. Reconstruct it when geometry or membership changes.

Run on the scene and distribute `water_input` (kg/m² per interval) with
`OutputTo` to the corresponding organs. [`SurfaceEnergy`](@ref) handles
retention, evaporation and drainage. Scene outputs `incident_rain`,
`intercepted_rain` and `direct_throughfall` are masses in kg per interval.
The intercepted amount is gross contact with organs, before runoff.
"""
struct RainInterception{K,T} <: AbstractRain_InterceptionModel
    plot_area::T
    rain_area::Dict{K,T}
    surface_area::Dict{K,T}
    covered_area::T
    function RainInterception(; plot_area::Real, rain_area::AbstractDict, surface_area::AbstractDict)
        isfinite(plot_area) && plot_area > 0 || throw(ArgumentError("Require a finite positive plot_area"))
        isempty(rain_area) && throw(ArgumentError("Expected at least one receiving object"))
        # A map loaded from a configuration file can have abstract values.
        area_type = promote_type(typeof(plot_area), valtype(rain_area), valtype(surface_area))
        if !isconcretetype(area_type)
            area_type = foldl(promote_type, (typeof(x) for x in
                Iterators.flatten((values(rain_area), values(surface_area)))); init=typeof(plot_area))
        end
        area_type <: Real || throw(ArgumentError("Expected real areas"))
        T = float(area_type)
        a = Dict(_rain_id(id) => T(value) for (id, value) in rain_area)
        K = keytype(a)
        s = Dict(_rain_id(id) => T(value) for (id, value) in surface_area)
        length(a) == length(rain_area) && length(s) == length(surface_area) ||
            throw(ArgumentError("Duplicate object ID after PlantSimEngine normalization"))
        keys(a) == keys(s) || throw(ArgumentError("Both area maps must contain the same object IDs"))
        all(x -> isfinite(x) && x >= 0, values(a)) ||
            throw(ArgumentError("Visible areas must be finite and nonnegative"))
        all(x -> isfinite(x) && x > 0, values(s)) ||
            throw(ArgumentError("Surface areas must be finite and positive"))
        covered = _covered_area(a)
        isfinite(covered) || throw(ArgumentError("Total visible area must be finite"))
        if covered > plot_area
            # A complete partition can exceed the domain by a few ulps.
            excess = covered - plot_area
            excess <= 16eps(T(plot_area)) ||
                throw(ArgumentError("Visible area exceeds the plot. Count only the first hit of each drop."))
            a[argmax(a)] -= excess
            covered = T(plot_area)
        end
        new{K,T}(plot_area, a, s, covered)
    end
end

Base.eltype(::RainInterception{K,T}) where {K,T} = T
PlantSimEngine.inputs_(::RainInterception) = NamedTuple()
PlantSimEngine.environment_inputs_(m::RainInterception) = (Precipitations=zero(m.plot_area),)
function PlantSimEngine.outputs_(m::RainInterception)
    z = zero(m.plot_area)
    return (water_input=PlantSimEngine.Distributed(PlantSimEngine.Default(z)),
        incident_rain=z, intercepted_rain=z, direct_throughfall=z)
end

function PlantSimEngine.variable_contracts_(::RainInterception)
    mass = PlantSimEngine.VariableContract(unit=:kg_water, basis=:scene,
        temporal=:timestep, aggregation=:amount, extent=:extensive)
    deposit = PlantSimEngine.VariableContract(unit=:kg_water, basis=:surface_area,
        temporal=:timestep, aggregation=:amount, extent=:intensive)
    return (water_input=deposit, incident_rain=mass, intercepted_rain=mass, direct_throughfall=mass)
end

function PlantSimEngine.output_policy(::Type{<:RainInterception})
    total = PlantSimEngine.Aggregate(PlantMeteo.SumReducer())
    return (incident_rain=total, intercepted_rain=total, direct_throughfall=total)
end
PlantSimEngine.Authoring.model_metadata(::RainInterception) = (
    hypothesis="Each vertical drop strikes its first surface or falls directly through a gap.",
    reference=nothing, maturity=:experimental,
    validation="Geometric occlusion, input conservation and coupled organ water budgets.",
)

function PlantSimEngine.run!(m::RainInterception, s, env, constants, context)
    # PlantMeteo supplies mm accumulated over this interval, numerically
    # equivalent to kg of liquid water per square metre of horizontal ground.
    P = env.Precipitations
    isfinite(P) && P >= 0 || throw(DomainError(P, "Precipitations must be finite and nonnegative"))
    targets = PlantSimEngine.output_targets(context, (:water_input,))
    ids = PlantSimEngine.object_ids(targets)
    length(ids) == length(m.rain_area) && all(id -> haskey(m.rain_area, id.value), ids) ||
        throw(ArgumentError("Rain projection does not match the output objects. Recompute it for this scene."))
    water = targets.columns.water_input
    for (i, id) in enumerate(ids)
        water[i] = P * m.rain_area[id.value] / m.surface_area[id.value]
    end
    s.incident_rain = P * m.plot_area
    s.intercepted_rain = P * m.covered_area
    s.direct_throughfall = P * (m.plot_area - m.covered_area)
    return nothing
end
