module RainGeometryTests
using PlantBiophysics, PlantSimEngine, PlantMeteo, Dates, Test
import PlantGeom, GeometryBasics, ArchimedLight

function plate(left, right, z; rise=0.)
    xyz = GeometryBasics.Point3f[(left,0,z), (right,0,z+rise), (right,1,z+rise), (left,1,z)]
    return GeometryBasics.Mesh(xyz, GeometryBasics.TriangleFace{Int}[(1,2,3), (1,3,4)])
end

# Half a square metre on top. Only the uncovered quarter of the second
# plate gets wet. A third, fully masked plate stays dry.
function canopy(; ground=false, overhang=0.)
    PlantGeom.make_scene(domain=(0.,0.,1.,1.)) do b
        for (id,m) in enumerate((plate(0.,0.5,2.),plate(0.25,0.75,1.),plate(0.,0.25,0.5)))
            PlantGeom.add_object!(b,m; id, group="canopy",type="Plate")
        end
        ground && PlantGeom.add_object!(b,plate(0.,1. + overhang,0.);
            id=4,group="soil",type="Soil")
    end
end

owner(id,node) = node.source_owner.source_instance_id
organ(id,node) = owner(id,node) == 4 ? nothing : owner(id,node)

function shower(model)
    surfaces = [Object(i; scale=:Surface, parent=:plot,
        status=Status(Ra_SW_f=150., Ri_LW_f=420., Gbₕ=0.01)) for i in (3,1,2)]
    weather = Weather([Atmosphere(T=25., Wind=1., Rh=0.5, Precipitations=p,
        duration=Minute(5)) for p in (0.2,0.)])
    targets = Many(scale=:Surface, within=SceneScope())
    scene = CompositeModel(Object(:plot; scale=:Scene), surfaces...;
        applications=(
            ModelSpec(model; on=One(scale=:Scene), outputs_to=(OutputTo(targets; coverage=:exact),)),
            ModelSpec(SurfaceEnergy(water_capacity=0.1); on=Many(scale=:Surface)),
        ), environment=weather)
    return run!(scene; steps=2, outputs=:all)
end

@testset "First contact on a square metre" begin
    for toricity in (true,false), ground in (true,false), pixel_size in (0.05,0.01)
        m = RainInterception(canopy(;ground); pixel_size, toricity, object_id=organ)
        @test m.rain_area[1] ≈ 0.5 atol=1e-6
        @test m.rain_area[2] ≈ 0.25 atol=1e-6
        @test iszero(m.rain_area[3])
        @test m.covered_area ≈ 0.75 atol=1e-6
        @test length(m.rain_area) == 3
        @test m.surface_area[2] ≈ 0.5
    end
    m = RainInterception(canopy(); pixel_size=0.01, object_id=organ)
    sim = shower(m)
    rows = collect_outputs(sim; sink=nothing)
    at(id,t,var) = only(r.value for r in rows if r.timestep==t && r.object_id==id && r.variable==var)
    @test at(1,1,:water_input) ≈ 0.2 atol=1e-6
    @test at(2,1,:water_input) ≈ 0.1 atol=1e-6
    @test at(3,1,:water_input) == 0.
    @test at(:plot,1,:direct_throughfall) ≈ 0.05 atol=1e-6
    @test at(1,2,:water_input) == 0.
    @test at(1,2,:evaporation) > 0.
    @test at(3,2,:evaporation) == 0.
    @test_throws ArgumentError RainInterception(canopy(ground=true,overhang=0.5);
        pixel_size=0.01, toricity=false)
    @test_throws ArgumentError RainInterception(canopy(); pixel_size=1.1)
    @test_throws ArgumentError RainInterception(canopy(); pixel_size=0.6)
    # Count the ground as a receiving plate. The whole domain is covered,
    # even when an integer number of requested pixels will not fit.
    for toricity in (true,false), pixel_size in (0.017,0.043)
        full = RainInterception(canopy(ground=true); pixel_size, toricity)
        @test full.covered_area ≈ full.plot_area atol=1e-10
    end
    boundary = PlantGeom.make_scene(domain=(0.,0.,1.,1.)) do b
        PlantGeom.add_object!(b,plate(0.75,1.25,2.); id=1,group="a",type="Plate")
        PlantGeom.add_object!(b,plate(0.,0.5,1.); id=2,group="a",type="Plate")
    end
    wrapped = RainInterception(boundary; pixel_size=0.01, toricity=true, object_id=owner)
    @test wrapped.rain_area[1] ≈ 0.5 atol=1e-6
    @test wrapped.rain_area[2] ≈ 0.25 atol=1e-6
end

@testset "Decimal plot boundaries in local and translated coordinates" begin
    for x in (0., 100., 1000.)
        scene = PlantGeom.make_scene(domain=(x,0.,x+0.3,1.)) do b
            PlantGeom.add_object!(b,plate(x,x+0.3,1.); id=1,group="a",type="Plate")
        end
        for toricity in (true, false)
            m = RainInterception(scene; pixel_size=0.01, toricity, object_id=(id,node)->"fruit")
            @test m.rain_area[:fruit] ≈ 0.3 atol=1e-12
            @test m.covered_area ≈ m.plot_area atol=1e-12
        end
    end
end

@testset "A tilted face and multiple components on a single organ" begin
    scene = PlantGeom.make_scene(domain=(0.,0.,1.,1.)) do b
        PlantGeom.add_object!(b,plate(0.,0.5,1.;rise=0.5); id=1,group="a",type="Plate")
        PlantGeom.add_object!(b,plate(0.5,1.,1.); id=2,group="a",type="Plate")
    end
    m = RainInterception(scene; pixel_size=0.01,
        object_id=(id,node)->owner(id,node)==1 ? :fruit : "fruit")
    @test m.rain_area[:fruit] ≈ 1. atol=1e-6
    @test m.surface_area[:fruit] ≈ 0.5 + sqrt(0.5) atol=1e-6
    @test m.covered_area <= m.plot_area
end
end
