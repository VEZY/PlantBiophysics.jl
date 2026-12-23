function light_scene(model; lai=(0.5, 2.0, 4.0), par=300.0, nir=250.0)
    objects = [Object(i; scale=:Canopy, status=Status(LAI=x)) for (i, x) in enumerate(lai)]
    on = Many(scale=:Canopy)
    light = ModelSpec(model; name=:light, on)
    applications = if model isa BeerShortwave
        # Both mean-leaf adapters must read the same object's current ground flux.
        source(var) = One(within=Self(), application=:light, var=var, policy=HoldLast())
        (light,
            ModelSpec(GroundToMeanLeafPPFD(); name=:ppfd, on,
                inputs=(aPPFD_ground=source(:aPPFD),)),
            ModelSpec(GroundToMeanLeafShortwave(); name=:shortwave, on,
                inputs=(Ra_SW_f_ground=source(:Ra_SW_f),)))
    else
        (light,)
    end
    environment = (duration=Hour(1), Ri_PAR_f=par, Ri_NIR_f=nir)
    return CompositeModel(objects...; applications, environment)
end

@testset "Light interception and ground-to-leaf conversion on $driver" begin
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    executor = PSE.GPU(driver; strict=true)
    constants = PlantMeteo.Constants(J_to_umol=4.0)
    for model in (Beer(0.5), BeerShortwave(0.5, 0.35), ConstantAbsorption(0.8, 0.2))
        cpu = run!(light_scene(model); constants)
        gpu = run!(light_scene(model); constants, executor, performance=true)
        applications = model isa BeerShortwave ? (:light, :ppfd, :shortwave) : (:light,)
        @test gpu_batches(gpu) == length(applications)
        for app in applications
            check_device(ext, gpu, app)
        end
        for id in 1:3
            ref, got = final_state(cpu, id), final_state(gpu, id)
            for name in keys(PSE.outputs_(model))
                @test getproperty(got, name) ≈ getproperty(ref, name) rtol=2e-6
            end
            if model isa BeerShortwave
                @test got.aPPFD_leaf_mean ≈ ref.aPPFD / ref.LAI rtol=2e-6
                @test got.Ra_SW_f_leaf_mean ≈ ref.Ra_SW_f / ref.LAI rtol=2e-6
            elseif model isa ConstantAbsorption
                @test got.aPPFD ≈ 960.0 rtol=2e-6
            end
        end
    end

    # As LAI approaches zero, the mean absorbed flux tends to incident flux × k.
    sparse = run!(light_scene(BeerShortwave(0.5, 0.35); lai=(1e-8, 2.0)); constants, executor)
    @test final_state(sparse, 1).aPPFD_leaf_mean ≈ 300 * 0.5 * 4 rtol=2e-6
    @test final_state(sparse, 1).Ra_SW_f_leaf_mean ≈ 300 * 0.5 + 250 * 0.35 rtol=2e-6

    # A bare canopy intercepts no light. Only its per-leaf mean is undefined.
    bare = run!(light_scene(Beer(0.5); lai=(0.0, 2.0)); executor)
    @test final_state(bare, 1).aPPFD == 0
    @test_throws DomainError run!(light_scene(BeerShortwave(0.5); lai=(1.0, 0.0)); executor)
    @test_throws DomainError run!(light_scene(ConstantAbsorption(0.8, 0.2); nir=-1.0); executor)
end
