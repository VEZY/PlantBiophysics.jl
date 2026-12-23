@testset "Prescribed temperature and local gas exchange on $driver" begin
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    executor = PSE.GPU(driver; strict=true)
    weather = Atmosphere(T=25., Cₐ=400., Rh=0.65, Wind=1., P=101.3, duration=Hour(1))
    function gas_scene(photo, law)
        leaves = [Object(i; scale=:Leaf, status=Status(aPPFD=q, Tₗ=25., Cₛ=400.,
            Dₗ=1., Ψₗ=-1.)) for (i,q) in enumerate((0., 800.))]
        return CompositeModel(leaves...; environment=weather, applications=(
            ModelSpec(photo; name=:carbon, on=Many(scale=:Leaf)),
            ModelSpec(law; name=:stomatal_conductance, on=Many(scale=:Leaf))))
    end

    for (photo, law) in ((Fvcb(), Medlyn(0.03, 12.)),
        (ConstantAGs(10.), ConstantGs(Gₛ=0.25)),
        (JohnsonBerry(gm=0.3), CuticularConductance(Tuzet(0.03, 12., -1.5, 2., 30.))))
        cpu = run!(gas_scene(photo, law))
        gpu = run!(gas_scene(photo, law); executor, performance=true)
        @test gpu_batches(gpu) == 1
        check_device(ext, gpu, :carbon)
        for id in 1:2, name in keys(PSE.outputs_(photo))
            @test isapprox(getproperty(final_state(gpu,id),name),
                getproperty(final_state(cpu,id),name); rtol=2e-4, atol=3e-4)
        end
    end

    # The first coupled FvcbIter trial needs the current boundary conductance.
    function iterative_scene()
        leaf_scene(Medlyn(0.03, 12.); n=4, photo=FvcbIter(α=0.24))
    end
    cpu = run!(iterative_scene())
    gpu = run!(iterative_scene(); executor, performance=true)
    @test gpu_batches(gpu) == 1
    check_leaf_outputs(cpu, gpu, 1:4)

    # Independent diffusion check for leaves exchanging CO₂ on two faces.
    function two_faces()
        leaves = [Object(i; scale=:Leaf, status=Status(aPPFD=900., Ra_SW_f=405.,
            sky_fraction=0.8, d=0.03)) for i in 1:2]
        return CompositeModel(leaves...; environment=weather, applications=(
            ModelSpec(Monteith(aₛᵥ=2, maxiter=100); name=:energy, on=Many(scale=:Leaf)),
            ModelSpec(FvcbIter(ΔT_A=1e-6, iter_A_max=80); name=:photosynthesis, on=Many(scale=:Leaf)),
            ModelSpec(Medlyn(0.03, 12.); name=:stomatal_conductance, on=Many(scale=:Leaf))))
    end
    cpu = run!(two_faces())
    gpu = run!(two_faces(); executor, performance=true)
    @test gpu_batches(gpu) == 1
    check_leaf_outputs(cpu, gpu, 1:2)
    for sim in (cpu, gpu)
        s = final_state(sim, 1)
        @test s.A > 0
        @test s.Cₛ ≈ weather.Cₐ - s.A / (2 * s.Gbc) atol=1e-4
        @test s.Cᵢ ≈ s.Cₛ - s.A / s.Gₛ atol=1e-3
    end

    # A missing cuticle is a domain error on both backends.
    @test_throws DomainError run!(gas_scene(FvcbMarquez(), Medlyn(0.03, 12.)); executor)
    # A root with a different input contract must decline before any device write.
    function energy_only(photo)
        leaves = [Object(i; scale=:Leaf, status=Status(Ra_SW_f=110.,
            sky_fraction=2., d=0.03, Gₗw=0.15, Cᵢ=300., aPPFD=900.)) for i in 1:2]
        return CompositeModel(leaves...; environment=weather, applications=(
            ModelSpec(Monteith(maxiter=100); name=:energy, on=Many(scale=:Leaf)),
            ModelSpec(photo; name=:photosynthesis, on=Many(scale=:Leaf))))
    end
    for photo in (ConstantA(0.), FvcbRaw())
        fallback = run!(energy_only(photo); executor=PSE.GPU(driver), performance=true)
        @test gpu_batches(fallback) == 0
        @test final_state(fallback, 1).λE == final_state(run!(energy_only(photo)), 1).λE
        @test_throws ArgumentError run!(energy_only(photo); executor)
    end
end
