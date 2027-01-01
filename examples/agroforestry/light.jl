import ArchimedLight, Dates, GeometryBasics, PlantGeom, PlantMeteo, PlantSimEngine

# Synthetic crowns with illustrative dimensions. All lengths are in metres.
# Each crown has four tiers, with leaf centres distributed along a golden spiral.
function agro_leaves(crowns)
    golden_angle = 180 * (3 - sqrt(5))
    leaves = mapreduce(vcat, crowns) do crown
        n = crown.n ÷ 4
        [begin
            angle = mod(i * golden_angle + 90 * tier, 360)
            radius = crown.radius * sqrt((i - 0.5) / n)
            center = (crown.x + radius * cosd(angle), radius * sind(angle),
                      crown.height - 0.15 * tier)
            (; species=crown.species, d=crown.d, length=crown.length,
               center, azimuth_deg=angle, inclination_deg=12 + 4 * tier)
        end for tier in 0:3 for i in 1:n]
    end
    return [(; id, leaf...) for (id, leaf) in enumerate(leaves)]
end

# Twelve points along an ellipse. Azimuth runs counterclockwise from +x,
# and the tip slopes down from the horizontal by the inclination angle.
function leaf_outline(leaf)
    x, y, z = leaf.center
    a = leaf.azimuth_deg
    b = leaf.inclination_deg
    return map(0:30:330) do angle
        u = 0.5 * leaf.length * cosd(angle)
        v = 0.5 * leaf.d * sind(angle)
        (x + u * cosd(b) * cosd(a) - v * sind(a),
         y + u * cosd(b) * sind(a) + v * cosd(a),
         z - u * sind(b))
    end
end

function agro_mesh(leaf)
    vertices = GeometryBasics.Point3f.(leaf_outline(leaf))
    # A triangle fan from the first boundary vertex covers the lamina once.
    faces = [GeometryBasics.TriangleFace{Int}(1, i, i + 1) for i in 2:length(vertices)-1]
    return GeometryBasics.Mesh(vertices, faces)
end

function agro_geometry(; shade=true)
    crowns = [
        (species=:cacao,  x=-0.39, height=1.66, radius=0.29, n=24, length=0.210, d=0.100, par=0.15, nir=0.80),
        (species=:coffee, x= 0.39, height=1.33, radius=0.24, n=24, length=0.165, d=0.075, par=0.12, nir=0.85),
        (species=:shade,  x= 0.00, height=3.55, radius=0.80, n=96, length=0.270, d=0.120, par=0.18, nir=0.83),
    ]
    # Keep both understory crowns, their object IDs and the forcing identical.
    shade || pop!(crowns)
    leaves = agro_leaves(crowns)
    scene = PlantGeom.make_scene(domain=(-1.0, -1.0, 1.0, 1.0)) do builder
        for leaf in leaves
            PlantGeom.add_object!(builder, agro_mesh(leaf);
                id=leaf.id, group=string(leaf.species), type="Leaf")
        end
    end

    return (; scene, leaves, crowns)
end

function agro_light(; shade=true)
    (; scene, leaves, crowns) = agro_geometry(; shade)
    # PAR and NIR coefficients are scattering fractions. The finite scene
    # contains only leaf surfaces, with no ground, stems or periodic copies.
    optics = ArchimedLight.models_for((
        string(c.species) => ("Leaf" => ArchimedLight.translucent(par=c.par, nir=c.nir),)
        for c in crowns
    )...)
    options = ArchimedLight.LightOptions(
        turtle_sectors=46, pixel_size=0.004, toricity=false, scattering=true,
    )
    simulation = ArchimedLight.LightSimulation(scene, optics; options)
    # One insertion per leaf. Map PlantGeom's source instance to the PSE ID
    # independently of the order in which the solver returns its components.
    light = ArchimedLight.ArchimedLightModel(simulation;
        object_resolver=owner -> leaves[owner.source_instance_id].id,
        output_schema=(:aPPFD, :Ra_SW_f, :sky_fraction, :area),
        par_energy_to_photon=4.57,
    )
    targets = PlantSimEngine.Many(scale=:Leaf, within=PlantSimEngine.SceneScope())
    application = PlantSimEngine.ModelSpec(light;
        name=:archimed_light, on=PlantSimEngine.One(scale=:Scene),
        outputs_to=(PlantSimEngine.OutputTo(targets; coverage=:exact),),
    )

    # One synthetic midday interval. Both spectral bands are in W m⁻².
    weather = PlantMeteo.Atmosphere(
        date=Dates.DateTime(2026, 3, 21, 12), duration=Dates.Hour(1),
        T=27.0, Wind=1.5, P=101.3, Rh=0.70, Cₐ=420.0,
        Ri_PAR_f=400.0, Ri_NIR_f=450.0, Ri_SW_f=850.0,
        sun_azimuth_deg=180.0, sun_elevation_deg=85.0, direct_fraction=0.75,
    )
    return (; application, weather, leaves, crowns)
end
