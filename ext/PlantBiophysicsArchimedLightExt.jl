module PlantBiophysicsArchimedLightExt

import ArchimedLight as AL
import PlantBiophysics: RainInterception

# Visibility is invariant across rain events for fixed geometry. Construct
# the scene model once and keep the rasterizer outside the time loop.
function RainInterception(scene::AL.PlantGeom.SceneGeometry; pixel_size::Real,
    toricity::Bool=true, object_id=(id, node) -> id)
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
    0 < pixel_size <= min(x1-x0, y1-y0) ||
        throw(ArgumentError("Pixel size must be positive and fit within both plot dimensions"))
    if !toricity
        # A finite light canvas can extend beyond the supplied rainfall domain.
        points = AL.GeometryBasics.coordinates(scene.merged_mesh)
        all(p -> x0 <= p[1] <= x1 && y0 <= p[2] <= y1, points) ||
            throw(ArgumentError("All finite scene vertices must lie inside the rainfall domain"))
    end
    plot_area = (x1 - x0) * (y1 - y0)
    optics = AL.models_for("*" => ("*" => AL.translucent(par=0., nir=0., transparency=0.),))
    # AL's periodic grid tiles the plot exactly, including when a dimension
    # is not a multiple of pixel_size. For vertical drops with every vertex
    # inside the plot, adjoining copies cannot contribute any extra hits.
    options = AL.LightOptions(; turtle_sectors=1, all_in_turtle=true, toricity=true,
        pixel_size, area_ratio=false, scattering=false, include_sky_fraction=false)
    sim = AL.LightSimulation(scene, optics; options)
    # One vertical direction, no transmission. Only read projected areas.
    step = AL.run_light(sim, AL.SkyState(180., 90., 1., 0., 1., 0.); step_duration_seconds=1.)
    visible = step.first_order.projected_area_per_node
    rain_area = Dict{Any,Float64}()
    surface_area = Dict{Any,Float64}()
    for (nid, node) in scene.nodes
        id = object_id(nid, node)
        isnothing(id) && continue # Ground is already included in the complement.
        a = node.area
        !isnothing(a) && isfinite(a) && a > 0 ||
            throw(ArgumentError("Missing or invalid mesh area for node $nid. Use compute_area=true."))
        # Sum component areas before dividing, even for completely hidden nodes.
        surface_area[id] = get(surface_area, id, 0.) + a
        rain_area[id] = get(rain_area, id, 0.) + get(visible, nid, 0.)
    end
    # Periodic bounds are rasterized in Float32. Remove round-off only.
    covered = sum(values(rain_area))
    if plot_area < covered <= plot_area * (1 + 16eps(Float32))
        id = argmax(rain_area)
        rain_area[id] -= covered - plot_area + 2eps(plot_area)
    end
    return RainInterception(; plot_area, rain_area, surface_area)
end

end
