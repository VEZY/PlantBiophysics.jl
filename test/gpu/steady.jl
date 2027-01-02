@testset "Prescribed carbon, stomata and steady energy on $driver" begin
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    executor = PSE.GPU(driver; strict=true)
    air = Atmosphere(T=25., P=100., Wind=1., Rh=0.6, duration=Minute(5))
    law = Buckley(Emax_mmol=6., p_nmol=150., b0=0.3)
    function steady_scene(energy; A=5.3, D=1., radiation=350., gb=0.015)
        leaves = [Object(i; scale=:Leaf, status=Status(A=a, Aₘ=am, Dₗ=d,
            Ra_SW_f=q, Ri_LW_f=energy.aₛₕ * black_body(air.T), Gbₕ=gb))
            for (i,(a,am,d,q)) in enumerate(((A,20.,D,radiation), (-1.,-1.,0.,0.),
                (12.,18.,2.,150.), (0.,0.,0.,0.)))]
        return CompositeModel(leaves...; environment=air, applications=(
            ModelSpec(law; name=:buckley, on=Many(scale=:Leaf)),
            ModelSpec(energy; name=:energy, on=Many(scale=:Leaf))))
    end
    for (heat, vapour) in ((1,1), (2,1), (2,2))
        energy = SteadyLeafEnergy(aₛₕ=heat, aₛᵥ=vapour)
        cpu = run!(steady_scene(energy))
        gpu = run!(steady_scene(energy); executor, performance=true)
        @test gpu_batches(gpu) == 2
        check_device(ext, gpu, :buckley)
        check_device(ext, gpu, :energy)
        @test final_state(gpu,1).Gₗw ≈ 0.3 rtol=2e-6
        @test final_state(gpu,2).Gₗw ≈ 0.012 rtol=2e-6
        for id in 1:4
            ref, s = final_state(cpu,id), final_state(gpu,id)
            for k in (:Gₛ, :Gₗw, :Tₗ, :Rn, :Ra_LW_f, :H, :λE)
                atol = k in (:Gₛ, :Gₗw) ? 2e-7 : k === :Tₗ ? 2e-4 : 0.004
                @test getproperty(s,k) ≈ getproperty(ref,k) atol=atol
            end
            @test s.Rn ≈ s.H + s.λE atol=0.002
        end
    end
    energy = SteadyLeafEnergy()
    no_exchange = run!(steady_scene(energy; gb=0.); executor)
    @test iszero(final_state(no_exchange, 1).λE)
    @test_throws DomainError run!(steady_scene(energy; A=21.); executor)
    @test_throws DomainError run!(steady_scene(energy; A=nextfloat(20.)); executor)
    @test_throws DomainError run!(steady_scene(energy; D=-1.); executor)
    @test_throws DomainError run!(steady_scene(energy; gb=-0.1); executor)
    @test_throws DomainError run!(steady_scene(energy; radiation=1e6); executor)
    # A standalone Buckley application is valid. An affine wrapper around
    # it would call gs_coupling, which this nonlinear law cannot supply.
    wrapped = CuticularConductance(law)
    @test isnothing(ext._leaf_model(wrapped))
    unsupported = CompositeModel(wrapped; environment=air, status=Status(A=5.3, Aₘ=20., Dₗ=1.))
    @test_throws ArgumentError run!(unsupported; executor)
end
