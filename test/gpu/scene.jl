# Shared scene for backend checks and timing. Load the driver in the caller.
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates

function leaf_tree(id, leaf_ids, law; overrides=(), photo=Fvcb(α=0.24))
    lights = (0., 250., 900., 1600.)
    leaves = map(leaf_ids) do i
        light = lights[mod1(i, 4)]
        # A forced assimilation only needs the radiation for Monteith.
        photons = photo isa ConstantAGs ? (;) : (aPPFD=light,)
        Object(i; scale=:Leaf, parent=id,
            status=Status(; photons..., Ra_SW_f=0.45light, sky_fraction=0.8, d=0.03, Ψₗ=-1.0))
    end
    template = CompositeModelTemplate((
        ModelSpec(Monteith(maxiter=100); name=:energy_balance, on=Many(scale=:Leaf)),
        ModelSpec(photo; name=:photosynthesis, on=Many(scale=:Leaf)),
        ModelSpec(law; name=:stomatal_conductance, on=Many(scale=:Leaf)),
    ))
    return ObjectInstance(id, template; root=Object(id; scale=:Plant, parent=:scene),
        objects=leaves, object_overrides=overrides)
end

function leaf_scene(law; n=131, overrides=(), photo=Fvcb(α=0.24))
    tree = leaf_tree(:tree, 1:n, law; overrides, photo)
    return canopy(tree)
end

function canopy(trees...)
    weather = Atmosphere(T=25., Wind=1.5, P=101.3, Rh=0.65, duration=Hour(1))
    return CompositeModel(Object(:scene; scale=:Scene), trees...; environment=weather)
end
