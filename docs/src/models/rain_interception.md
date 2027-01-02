# Rain interception

How much of a shower reaches a fruit? [`RainInterception`](@ref) uses the
area visible from above to find the first surface hit by each vertical drop.
[`SurfaceEnergy`](@ref) then tracks water on each non-transpiring organ.

## Follow a shower and a dry interval

A 0.2 mm shower falls on one square metre. The fruit exposes 0.25 m²
to the rain and the water spreads over 1 m² of skin. The fruit receives
0.05 kg. The other 0.15 kg passes directly through the gaps.

```@example shower
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

rain = RainInterception(plot_area=1.0,
    rain_area=Dict(:fruit => 0.25), surface_area=Dict(:fruit => 1.0))
weather = Weather([Atmosphere(T=25.0, Wind=1.0, Rh=0.5,
    Precipitations=p, duration=Minute(5)) for p in (0.2, 0.0)])
targets = Many(scale=:Fruit, within=SceneScope())
orchard = CompositeModel(
    Object(:plot; scale=:Scene),
    Object(:fruit; scale=:Fruit, parent=:plot,
        status=Status(Ra_SW_f=150.0, Ri_LW_f=420.0, Gbₕ=0.01));
    applications=(
        ModelSpec(rain; on=One(scale=:Scene),
            outputs_to=(OutputTo(targets; coverage=:exact),)),
        ModelSpec(SurfaceEnergy(water_capacity=0.1); on=Many(scale=:Fruit)),
    ), environment=weather)

rows = collect_outputs(run!(orchard; steps=2, outputs=:all); sink=nothing)
at(t, v) = only(r.value for r in rows if r.timestep == t && r.variable == v)
[(step=t, gaps=at(t, :direct_throughfall), deposit=at(t, :water_input),
  evaporated=at(t, :evaporation), left=at(t, :surface_water)) for t in 1:2]
```

Use the **accumulated depth per interval** in mm for `Precipitations`.
For example, 12 mm/h over five minutes gives 1 mm. Each mm equals
1 kg of water per m² of horizontal ground. Schedule the two models once
per weather interval. Each organ gets a `water_input` in kg/m² of surface
equal to the depth times its `rain_area / surface_area`. Include sheltered
organs with a zero rain area. The keys must match the target object IDs.
PlantSimEngine treats `"fruit"`, `:fruit` and `ObjectId(:fruit)` as the same
object. Use one key per object in each area map.

## Project a 3D scene once

With ArchimedLight 0.5 loaded, replace the constructor above with a projection
of a PlantGeom scene. Here the geometry's source instance IDs match the
PlantSimEngine IDs and the mesh contains only organ surfaces.

```julia
using ArchimedLight
rain = RainInterception(scene; pixel_size=0.002, toricity=false,
    object_id=(id, node) -> node.source_owner.source_instance_id)
```

Use local coordinates in metres, a horizontal plot domain and meshes with
computed area. Choose a pixel size up to 0.5 m that fits both plot dimensions.
For a finite plot, keep all vertices inside the domain. Use `toricity=true`
for a repeating plot where overhanging meshes wrap around. In both cases
the grid fits the plot, so the actual pixel dimensions may differ slightly
from the requested size. The model applies each object's fraction of
the raster to the declared plot area. Return `nothing` from `object_id` for the ground.
The model adds areas of components with a common ID before distributing
their combined water. Represent only the physical area over which the
film spreads. Check convergence by halving the pixel size for narrow organs.

A single opaque vertical beam gives the projected areas after occlusion.
Scattering, transmission and the light model's area correction are off.
The projection is a fixed snapshot. Rebuild it after growth, pruning or
movement, even if IDs stay the same. Treat both area dictionaries as
read-only. The rain application runs on the CPU.

## Compare with a rain gauge

All three scene outputs are in kg per interval. `incident_rain` equals
`intercepted_rain` (gross contact) plus `direct_throughfall` (gaps).
If all drainage reaches the ground, add the sum of each organ's `runoff`
times its surface area to the gap flux before comparing with a gauge.
Divide by plot area to express the total in mm.

The current model omits wind-driven rain, splash, stemflow and capture of
drips by lower organs. It treats deposition as instantaneous at the start
of each interval. Use short intervals when storage empties or fills quickly.
For measurements and a worked 3D canopy, see
[`examples/rain`](https://github.com/VEZY/PlantBiophysics.jl/tree/master/examples/rain).
