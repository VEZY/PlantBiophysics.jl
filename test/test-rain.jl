module RainTests
using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo

function orchard(rain; ids=(:bottom, :hidden, :top), amounts=(0.2, 0., 0.01))
    fruits = [Object(id; scale=:Fruit, parent=:plot,
        status=Status(Ra_SW_f=150., Ri_LW_f=420., Gbₕ=0.01)) for id in ids]
    meteo = Weather([Atmosphere(T=25., Wind=1., Rh=0.5, Precipitations=p,
        duration=Minute(5)) for p in amounts])
    receivers = Many(scale=:Fruit, within=SceneScope())
    return CompositeModel(Object(:plot; scale=:Scene), fruits...;
        applications=(
            ModelSpec(rain; name=:shower, on=One(scale=:Scene),
                outputs_to=(OutputTo(receivers; coverage=:exact),)),
            ModelSpec(SurfaceEnergy(water_capacity=0.1); on=Many(scale=:Fruit)),
        ), environment=meteo)
end

@testset "Vertical rain, drainage and subsequent drying" begin
    rain = RainInterception(plot_area=1.,
        rain_area=Dict(:top=>0.5, :bottom=>0.25, :hidden=>0.),
        surface_area=Dict(:top=>0.5, :bottom=>1., :hidden=>0.5))
    @test PlantSimEngine.Authoring.validate_model(rain).valid
    rows = collect_outputs(run!(orchard(rain); steps=3, outputs=:all); sink=nothing)
    at(id, t, var) = only(r.value for r in rows if r.timestep == t &&
        r.object_id == id && r.variable == var)
    @test at(:top, 1, :water_input) ≈ 0.2
    @test at(:bottom, 1, :water_input) ≈ 0.05
    @test at(:top, 1, :runoff) ≈ 0.1
    @test at(:top, 2, :water_input) == 0
    @test at(:top, 2, :evaporation) > 0
    @test at(:hidden, 1, :water_input) == at(:hidden, 3, :surface_water) == 0
    for (t,p) in enumerate((0.2,0.,0.01))
        incoming = at(:plot,t,:incident_rain)
        gaps = at(:plot,t,:direct_throughfall)
        @test incoming ≈ p
        @test gaps ≈ p/4
        @test incoming ≈ gaps + at(:plot,t,:intercepted_rain)
        accounted = gaps
        for (id,area) in rain.surface_area
            previous = t == 1 ? 0. : at(id,t-1,:surface_water)
            accounted += area * (at(id,t,:surface_water) - previous +
                at(id,t,:evaporation) + at(id,t,:runoff))
        end
        @test incoming ≈ accounted atol=1e-14
    end
    @test_throws ArgumentError run!(orchard(rain; ids=(:top,:bottom,:new)))
    @test_throws DomainError run!(orchard(rain; amounts=(-1.,)))

    named = RainInterception(plot_area=1.,
        rain_area=Dict("top"=>0.5, "bottom"=>0.25, "hidden"=>0.),
        surface_area=Dict(ObjectId(id)=>v for (id,v) in rain.surface_area))
    @test named.rain_area == rain.rain_area
    @test final_state(run!(orchard(named; amounts=(0.2,))), :top).water_input ≈ 0.2
    aliases = Dict{Any,Float64}("top"=>0.25, :top=>0.25)
    @test_throws ArgumentError RainInterception(plot_area=1., rain_area=aliases, surface_area=aliases)
end

@testset "First contact area" begin
    one_fruit(a,s,p=1.) = RainInterception(plot_area=p, rain_area=Dict(1=>a), surface_area=Dict(1=>s))
    @test eltype(one_fruit(0.1f0, 0.3f0, 1f0)) == Float32
    areas = Dict{Symbol,Any}(:a => 0.1, :b => 0.2)
    full = RainInterception(plot_area=0.3, rain_area=areas, surface_area=areas)
    @test full.covered_area == 0.3
    @test sum(values(full.rain_area)) ≈ full.plot_area
    @test areas[:b] == 0.2
    @test eltype(full) == Float64
    for (T, n) in ((Float32, 1000), (Float32, 10_000), (Float64, 10_000))
        tiles = Dict(i=>T(1/n) for i in 1:n)
        tiled = RainInterception(plot_area=one(T), rain_area=tiles, surface_area=tiles)
        @test tiled.covered_area === one(T)
    end
    @test_throws ArgumentError one_fruit("0.1",1.)
    @test_throws ArgumentError one_fruit(-1.,1.)
    @test_throws ArgumentError one_fruit(1.,0.)
    @test_throws ArgumentError one_fruit(1.1,2.)
    @test_throws ArgumentError one_fruit(NaN,1.)
    @test_throws ArgumentError one_fruit(0.,1.,Inf)
    @test_throws ArgumentError RainInterception(plot_area=1.,
        rain_area=Dict(1=>0.1),surface_area=Dict(2=>0.1))
end
end
