@testset "Transport, cuticle and the accepted energy state on $driver" begin
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    executor = PSE.GPU(driver; strict=true)
    base = Fvcb(α=0.24)
    models = (FvcbMarquez(; base), FvcbRectangularMarquez(; base, gm=0.3),
        JohnsonBerry(; base, gm=0.3), JohnsonBerryThermal(; base, gm=0.3))
    laws = (Medlyn(0.03, 12.), Tuzet(0.03, 12., -1.5, 2., 30.), ConstantGs(Gₛ=0.25))
    for (i, photo) in pairs(models)
        law = CuticularConductance(laws[mod1(i, length(laws))]; gcw=0.004)
        scene() = leaf_scene(law; n=4, photo)
        cpu = run!(scene())
        gpu = run!(scene(); executor, performance=true)
        @test gpu_batches(gpu) == 1
        check_device(ext, gpu, :tree__energy_balance)
        check_leaf_outputs(cpu, gpu, 1:4)
        for id in 1:4
            leaf = final_state(gpu, id)
            @test leaf.iter < 100
            @test abs(leaf.Rn - leaf.λE - leaf.H) < 1e-4
            @test leaf.C꜀ ≈ leaf.Cᵢ - leaf.A / photo.gm atol=1e-4
            @test leaf.Gₗw ≈ leaf.Gₛ * PlantMeteo.Constants().Gsc_to_Gsw + law.gcw atol=1e-6
        end
        @test final_state(gpu, 1).A < 0 < final_state(gpu, 4).A
    end
end

@testset "Independent applications on $driver" begin
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    executor = PSE.GPU(driver; strict=true)
    function organ_scene(model)
        objects = [Object(i; scale=:Organ, status=Status(A=10., Dₗ=1., Cₛ=400., Ψₗ=-1.,
            structural_mass_gDM=200.0i, organ_temperature_C=15.0+10i)) for i in 1:3]
        return CompositeModel(objects...; applications=(ModelSpec(model; name=:organ,
            on=Many(scale=:Organ)),), environment=(duration=Hour(1),))
    end
    respiration = Q10MaintenanceRespiration(Q10=2., Mr=0.01, T_ref=25., P_alive=0.5)
    for model in (respiration, ConstantA(18.), Medlyn(0.03, 12.), Tuzet(0.03, 12., -1.5, 2., 30.),
        ConstantGs(Gₛ=0.15), CuticularConductance(ConstantGs(Gₛ=0.15)))
        cpu = run!(organ_scene(model))
        gpu = run!(organ_scene(model); executor, performance=true)
        @test gpu_batches(gpu) == 1
        check_device(ext, gpu, :organ)
        for i in 1:3, name in keys(PSE.outputs_(model))
            value = getproperty(final_state(gpu, i), name)
            @test value ≈ getproperty(final_state(cpu, i), name) rtol=2e-6
        end
        if model === respiration
            @test final_state(gpu, 2).Rm_gCH2O_per_day_at_T ≈ 4.0
            @test final_state(gpu, 2).Rm_CO2_umol_s ≈ 4e6 / 30.026 / 86400 rtol=2e-6
        end
    end
end

include("../monteith-cases.jl")
@testset "Low-wind energy balance on $driver" begin
    for (photo, law, width, photons, root, energy) in low_wind_cases()
        scene, weather = low_wind_leaf(energy, photo, law, width, photons)
        sim = run!(scene; executor=PSE.GPU(driver; strict=true), performance=true)
        @test gpu_batches(sim) == 1
        check_low_wind(final_state(sim, 1), energy, weather, root)
    end
end
