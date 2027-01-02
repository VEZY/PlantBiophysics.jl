module PlantBiophysicsArchimedLightExt

import ArchimedLight as AL
import PlantBiophysics: RainInterception, _rain_id, _covered_area

# Visibility is invariant across rain events for fixed geometry. Construct
# the scene model once and keep the rasterizer outside the time loop.
function RainInterception(scene::AL.PlantGeom.SceneGeometry; pixel_size::Real,
    toricity::Bool=true, object_id=(id, node) -> id)
    return _rain_projection(scene, nothing, pixel_size, toricity, object_id)
end

function RainInterception(light::AL.LightSimulation; pixel_size::Real=light.options.pixel_size,
    toricity::Bool=light.options.toricity, object_id=(id, node) -> id)
    return _rain_projection(light.scene, light, pixel_size, toricity, object_id)
end

function _rain_projection(scene, light, pixel_size, toricity, object_id)
    # Keep 0.4 available for existing light-only applications. The 0.5
    # raster boundary fixes are required for rain over a prescribed plot.
    Base.pkgversion(AL) >= v"0.5.0" ||
        throw(ArgumentError("Rain projection requires ArchimedLight 0.5 or later. Alternatively, supply the two area maps."))
    if hasproperty(scene, :units) && scene.units.length != AL.PlantGeom.SceneUnits().length
        throw(ArgumentError("Convert the rain scene to metres before projection"))
    end
    bounds = scene.scene_xy_bounds
    isnothing(bounds) && throw(ArgumentError("Rain projection requires a horizontal plot domain"))
    x0, y0, x1, y1 = Float64.(bounds)
    x1 > x0 && y1 > y0 && all(isfinite, bounds) ||
        throw(ArgumentError("Expected a finite plot domain with positive width and height"))
    0 < pixel_size <= min(0.5, x1-x0, y1-y0) ||
        throw(ArgumentError("Pixel size must be positive, fit inside the plot and be at most 0.5 m"))
    # ArchimedLight 0.5 stores plot corners and the raster area in Float32.
    # Compare edges at that precision, then apply the measured cover
    # fractions to the declared plot, including for a translated scene.
    left, bottom, right, top = Float32.(bounds)
    width, height = right - left, top - bottom
    grid_area = Float64(max(width, Float32(pixel_size)) * max(height, Float32(pixel_size)))
    width > 0 && height > 0 && isfinite(grid_area) && grid_area > 0 ||
        throw(ArgumentError("Plot cannot be resolved in Float32. Use local coordinates in metres."))
    if !toricity
        # A finite light canvas can extend beyond the supplied rainfall domain.
        points = AL.GeometryBasics.coordinates(scene.merged_mesh)
        all(p -> left <= Float32(p[1]) <= right && bottom <= Float32(p[2]) <= top, points) ||
            throw(ArgumentError("All finite scene vertices must lie inside the rainfall domain"))
    end
    plot_area = (x1 - x0) * (y1 - y0)
    scale = plot_area / grid_area
    # AL's periodic grid tiles the plot exactly, including when a dimension
    # is not a multiple of pixel_size. For vertical drops with every vertex
    # inside the plot, adjoining copies cannot contribute any extra hits.
    visible = _rain_areas(light, scene, pixel_size)
    rain_area = Dict{Any,Float64}()
    surface_area = Dict{Any,Float64}()
    # The zenith map includes sheltered surfaces with zero area and omits
    # virtual sensors. Join by geometry ID, independently of dictionary order.
    for (nid, projected) in visible
        node = scene.nodes[nid]
        target = object_id(nid, node)
        isnothing(target) && continue # Ground is already included in the complement.
        id = _rain_id(target)
        a = node.area
        !isnothing(a) && isfinite(a) && a > 0 ||
            throw(ArgumentError("Missing or invalid mesh area for node $nid. Use compute_area=true."))
        # Sum component areas before dividing, even for completely hidden nodes.
        surface_area[id] = get(surface_area, id, 0.) + a
        rain_area[id] = get(rain_area, id, 0.) + scale * projected
    end
    # Visible areas accumulate many small pixel contributions per node.
    covered = _covered_area(rain_area)
    if plot_area < covered <= plot_area * (1 + 16eps(Float32))
        id = argmax(rain_area)
        rain_area[id] -= covered - plot_area + 2eps(plot_area)
    end
    return RainInterception(; plot_area, rain_area, surface_area)
end

function _rain_areas(light::AL.LightSimulation, scene, pixel_size)
    if isdefined(AL, :zenith_areas)
        return AL.zenith_areas(light; pixel_size, toricity=true)
    end
    # ArchimedLight 0.5.0 can project a physical scene, but replacing all
    # optics with opaque surfaces would turn sensors into rain collectors.
    for group in values(light.models), type in values(group.types)
        model = type.interception
        isnothing(model) && continue
        if model.sensor || lowercase(strip(model.model)) in ("virtualsensor", "ignore")
            throw(ArgumentError("Virtual sensors and ignored geometry require ArchimedLight with zenith_areas. Alternatively, pass a scene containing only physical surfaces."))
        end
    end
    return _rain_areas(nothing, scene, pixel_size)
end

function _rain_areas(::Nothing, scene, pixel_size)
    optics = AL.models_for("*" => ("*" => AL.translucent(par=0., nir=0., transparency=0.),))
    options = AL.LightOptions(; turtle_sectors=1, all_in_turtle=true, toricity=true,
        pixel_size, area_ratio=false, scattering=false, include_sky_fraction=false)
    sim = AL.LightSimulation(scene, optics; options)
    if isdefined(AL, :zenith_areas)
        return AL.zenith_areas(sim)
    end
    step = AL.run_light(sim, AL.SkyState(180., 90., 1., 0., 1., 0.); step_duration_seconds=1.)
    return step.first_order.projected_area_per_node
end

end
