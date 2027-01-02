@testset "C₄ gas exchange on $driver" begin
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    executor = PSE.GPU(driver; strict=true)
    weather = Atmosphere(T=25., P=100., Rh=0.6, Wind=1., duration=Hour(1))

    function c4_scene(photo, law=nothing; Ci=250.)
        inputs = isnothing(law) ? (Cᵢ=Ci,) : (Cₛ=400., Dₗ=1., Ψₗ=-0.5)
        leaves = [Object(i; scale=:Leaf, status=Status(; aPPFD=q, Tₗ=25., inputs...))
            for (i,q) in enumerate((0., 9.380307607310976, 800., 1700.))]
        carbon = ModelSpec(photo; name=:carbon, on=Many(scale=:Leaf))
        applications = isnothing(law) ? (carbon,) : (carbon,
            ModelSpec(law; name=:stomatal_conductance, on=Many(scale=:Leaf)))
        return CompositeModel(leaves...; environment=weather, applications)
    end

    laws = (ConstantGs(Gₛ=0.15), Medlyn(0.02, 3.), Tuzet(0.02, 5., -1.5, 2., 10.))
    for gmRef in (Inf, 1.0), law in (nothing, laws...)
        photo = isnothing(law) ? C4Raw(; gmRef) : C4(; gmRef)
        cpu = run!(c4_scene(photo, law))
        gpu = run!(c4_scene(photo, law); executor, performance=true)
        @test gpu_batches(gpu) == 1
        check_device(ext, gpu, :carbon)
        for id in 1:4, name in keys(PSE.outputs_(photo))
            value = getproperty(final_state(gpu,id),name)
            @test value == Float32(value)
            @test value ≈ getproperty(final_state(cpu,id),name) rtol=2e-4 atol=3e-4
        end
        @test final_state(gpu,1).A ≈ -0.4 atol=1e-6
        if isnothing(law)
            if isinf(gmRef)
                @test final_state(gpu,4).A ≈ 34.62990838839925 atol=1e-4
            end
        else
            @test abs(final_state(gpu,2).A) < 1e-5 # light compensation
            for id in 1:4
                s = final_state(gpu,id)
                @test s.A ≈ s.Gₛ * (400 - s.Cᵢ) atol=0.003
                @test s.C꜀ > s.Cᵢ >= 0
            end
        end
    end

    # A nested call shares one device work item with the parent and stomata.
    for law in laws
        scene() = leaf_scene(law; n=4, photo=C4(gmRef=1.0))
        cpu = run!(scene())
        gpu = run!(scene(); executor, performance=true)
        @test gpu_batches(gpu) == 1
        check_device(ext, gpu, :tree__energy_balance)
        check_leaf_outputs(cpu, gpu, 1:4)
        for id in 1:4
            s = final_state(gpu,id)
            @test s.iter < 100
            @test s.H + s.λE ≈ s.Rn atol=1e-4
        end
    end
    @test_throws DomainError run!(c4_scene(C4Raw(); Ci=-1.); executor)
    @test_throws DomainError run!(c4_scene(C4(), ConstantGs(Gₛ=0.)); executor)
    @test_throws DomainError run!(c4_scene(C4(), CuticularConductance(laws[2])); executor)
end
