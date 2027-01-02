module SurfaceEnergyTests

using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo

const c = Constants()
const air = Atmosphere(T=25., Wind=1., Rh=0.5, duration=Minute(5))

function step(m; sw=150., lw=420., gb=0.01, water=0., env=air)
    s = Status(; PlantSimEngine.outputs_(m)..., Ra_SW_f=sw, Ri_LW_f=lw,
        Gbₕ=gb, water_input=water)
    run!(m, s, env, c, nothing)
    return s
end

@testset "Non-transpiring surface" begin
    dry = SurfaceEnergy(water_capacity=0.)
    film = SurfaceEnergy(water_capacity=0.1)
    @test PlantSimEngine.Authoring.validate_model(film).valid
    @test_throws ArgumentError SurfaceEnergy(water_capacity=-1.)
    @test_throws ArgumentError SurfaceEnergy(water_capacity=0.1, initial_water=0.2)
    @test_throws ArgumentError SurfaceEnergy(water_capacity=0., heat_capacity=1000.)
    @test_throws ArgumentError SurfaceEnergy(water_capacity=0., ε=0.)
    @test_throws ArgumentError SurfaceEnergy(-1., 0., 0., 0., 0.95)
    @test_throws ArgumentError step(film; water=-0.1)
    @test_throws ArgumentError step(film; gb=NaN)
    @test_throws DomainError step(film; sw=1e5)
    @test eltype(SurfaceEnergy(water_capacity=1f0)) == Float32

    @testset "Dry equilibrium and thermal inertia" begin
        # A black enclosure at 25 °C and air at 25 °C give zero net flux.
        lw = c.σ * (air.T + 273.15)^4
        a = step(dry; sw=0., lw)
        @test a.organ_temperature_C ≈ air.T atol=1e-8
        @test abs(a.Rn) < 1e-8
        @test a.evaporation == a.λE == a.heat_storage == 0
        # No convection, closed-form radiative equilibrium.
        r = step(dry; gb=0., lw)
        @test r.organ_temperature_C ≈ ((150/dry.ε + lw)/c.σ)^0.25 - 273.15
        heated = step(dry; lw)
        @test heated.organ_temperature_C > air.T
        @test step(film; lw).organ_temperature_C ≈ heated.organ_temperature_C
        inert = step(SurfaceEnergy(water_capacity=0., heat_capacity=6000.,
            initial_temperature=air.T); lw)
        @test air.T < inert.organ_temperature_C < heated.organ_temperature_C
        @test inert.heat_storage ≈ 6000*(inert.organ_temperature_C - air.T)/300
        @test inert.Rn ≈ inert.H + inert.heat_storage atol=1e-8
    end

    @testset "Deposit, drying and dew" begin
        # Water-limited evaporation must change the temperature solve itself.
        a = step(film; water=0.002)
        @test a.surface_water == 0
        @test a.evaporation == 0.002
        @test a.λE ≈ air.λ * 0.002 / 300
        @test a.organ_temperature_C < step(dry).organ_temperature_C
        @test a.Rn ≈ a.λE + a.H atol=1e-8

        b = step(film; water=0.12)
        @test b.runoff ≈ 0.02
        @test 0 < b.surface_water < 0.1
        @test b.organ_temperature_C < a.organ_temperature_C
        deficit = e_sat(b.organ_temperature_C)/(b.organ_temperature_C+273.15) - air.e/298.15
        @test b.evaporation ≈ 300 * 0.01075 * 1000 * 0.018 / 8.314 * deficit
        @test b.surface_water + b.evaporation + b.runoff ≈ 0.12

        humid = Atmosphere(T=25., Rh=1., Wind=1., duration=Minute(5))
        dew = step(film; sw=0., lw=350., env=humid)
        @test dew.λE < 0 && dew.evaporation < 0
        @test dew.surface_water ≈ -dew.evaporation
        @test dew.Rn ≈ dew.H + dew.λE atol=1e-8
        full = step(film; sw=0., lw=350., env=humid, water=0.1)
        @test full.surface_water == 0.1
        @test full.runoff ≈ -full.evaporation
        full.water_input = 0.
        full.surface_water = Float64(0.1f0)
        run!(film, full, humid, c, nothing)
        @test full.surface_water == 0.1
        @test full.runoff + full.evaporation ≈ Float64(0.1f0) - 0.1 atol=1e-15
        full.surface_water = 0.1001
        @test_throws ArgumentError run!(film, full, humid, c, nothing)
    end

    @testset "Water is held by the object across weather intervals" begin
        # The same model instance runs on two organs. One receives a local
        # pulse per step. No application may debit the other organ's store.
        model = SurfaceEnergy(water_capacity=0.1, initial_water=0.002)
        scene = CompositeModel(
            Object(:sheltered; scale=:Fruit, status=Status(Ra_SW_f=150., Ri_LW_f=420., Gbₕ=0.01)),
            Object(:exposed; scale=:Fruit, status=Status(Ra_SW_f=150., Ri_LW_f=420., Gbₕ=0.01, water_input=0.1));
            applications=(ModelSpec(model; name=:energy, on=Many(scale=:Fruit)),),
            environment=Weather([air, air, air]))
        rows = collect_outputs(run!(scene; steps=3, outputs=:all); sink=nothing)
        value(id,t,v) = only(x.value for x in rows if x.object_id == id &&
            x.timestep == t && x.variable == v)
        @test value(:sheltered,1,:evaporation) ≈ 0.002
        @test value(:sheltered,2,:evaporation) == 0
        @test value(:exposed,2,:evaporation) > 0
        for (id, input) in ((:sheltered,0.),(:exposed,0.1))
            lost = sum(value(id,t,:evaporation) + value(id,t,:runoff) for t in 1:3)
            @test input*3 + 0.002 ≈ lost + value(id,3,:surface_water)
        end
    end

    @testset "Transpiring leaf and wet fruit in a single scene" begin
        leaves = Many(scale=:Leaf)
        scene = CompositeModel(
            Object(:leaf; scale=:Leaf, status=Status(aPPFD=800., Ra_SW_f=300., d=0.03, sky_fraction=0.8)),
            Object(:fruit; scale=:Fruit, status=Status(Ra_SW_f=150., Ri_LW_f=420., Gbₕ=0.01));
            applications=(
                ModelSpec(Monteith(maxiter=100); name=:leaf_energy, on=leaves),
                ModelSpec(Fvcb(); on=leaves),
                ModelSpec(Medlyn(0.03, 12.); on=leaves),
                ModelSpec(SurfaceEnergy(water_capacity=0.1, initial_water=0.002);
                          name=:fruit_energy, on=Many(scale=:Fruit)),
            ), environment=Weather([air, air]))
        sim = run!(scene; steps=2, outputs=:all)
        leaf, fruit = final_state(sim, :leaf), final_state(sim, :fruit)
        @test leaf.A > 0 && leaf.λE > 0
        @test leaf.Rn ≈ leaf.H + leaf.λE
        @test iszero(fruit.λE) && iszero(fruit.surface_water)
        @test fruit.organ_temperature_C ≈ step(dry).organ_temperature_C
        rows = collect_outputs(sim; sink=nothing)
        @test only(r.value for r in rows if r.timestep == 1 && r.object_id == :fruit &&
            r.variable == :evaporation) ≈ 0.002
    end

    @testset "Organ temperature drives respiration" begin
        resp = Q10MaintenanceRespiration(Q10=2., Mr=0.002, T_ref=25., P_alive=0.5)
        scene = CompositeModel(film, resp;
            status=Status(Ra_SW_f=150., Ri_LW_f=420., Gbₕ=0.01, water_input=0.002,
                structural_mass_gDM=1000.), environment=air)
        run!(scene)
        s = only(model_objects(scene)).status
        @test s.organ_temperature_C ≈ step(film; water=0.002).organ_temperature_C
        @test s.Rm_gCH2O_per_day_at_T ≈ 2^((s.organ_temperature_C-25)/10)
    end
end
end
