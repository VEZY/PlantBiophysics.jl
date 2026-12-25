@testset "Prescribed and iterative intercellular CO₂ on $driver" begin
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    weather = Atmosphere(T=25., Cₐ=400., Rh=0.65, Wind=1., P=101.3, duration=Hour(1))

    function carbon_scene(photo)
        light = (0., 4., 450., 1300.)
        leaves = map(eachindex(light)) do i
            inputs = photo isa FvcbRaw ? (Cᵢ=(10., 245., 42.75, 350.)[i],) :
                (Gbc=0.6 + 0.05i, Dₗ=1.)
            Object(i; scale=:Leaf, status=Status(;
                aPPFD=light[i], Tₗ=i == 4 ? 29. : 25., inputs...))
        end
        carbon = ModelSpec(photo; name=:leaf_carbon, on=Many(scale=:Leaf))
        applications = photo isa FvcbRaw ? (carbon,) :
            (carbon, ModelSpec(Medlyn(0.03, 6.); name=:stomatal_conductance, on=Many(scale=:Leaf)))
        return CompositeModel(leaves...; applications, environment=weather)
    end

    for photo in (FvcbRaw(), FvcbIter(iter_A_max=40, ΔT_A=1e-5))
        cpu = run!(carbon_scene(photo))
        gpu = run!(carbon_scene(photo); executor=PSE.GPU(driver; strict=true), performance=true)
        @test gpu_batches(gpu) == 1
        check_device(ext, gpu, :leaf_carbon)
        for i in 1:4, name in keys(PSE.outputs_(photo))
            expected = getproperty(final_state(cpu, i), name)
            actual = getproperty(final_state(gpu, i), name)
            @test isapprox(actual, expected; atol=3e-4, rtol=2e-4)
        end
        @test final_state(gpu, 4).A > 0
        if photo isa FvcbRaw
            @test final_state(gpu, 1).A ≈ -photo.RdRef atol=2e-6
            # At the reference temperature and Cᵢ = Γ*, only respiration remains.
            @test final_state(gpu, 3).A ≈ -photo.RdRef atol=2e-6
        else
            # In dim light the first and second estimates of A are negative
            # and distinct. The conductance should reflect the final estimate.
            leaf = final_state(gpu, 2)
            @test leaf.A < 0
            @test leaf.Gₛ ≈ 0.03 + 7 * leaf.A / 400 atol=2e-6
        end
    end
end
