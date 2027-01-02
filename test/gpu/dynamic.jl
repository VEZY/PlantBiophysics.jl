@testset "Stomatal response and malate storage on $driver" begin
    executor = PSE.GPU(driver; strict=true)
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    # PlantSimEngine uses a fixed base step within a simulation.
    seconds = (3, 3, 3, 3)
    kinetics = StomatalDynamics(opening_s=6., closing_s=12., initial_gs=0.1)
    # 100.3 rounds up in Float32. Keep running after the store has filled.
    cam = CAMCarbonBalance(capacity=100.3, initial=50.)
    function response_scene(; target=0.3, release=10., dt=first(seconds))
        leaves = (
            Object(1; scale=:Leaf, status=Status(Gₛ=target, cam_fixation=10.,
                cam_release=1., A_sc=-0.25, R_dv=0.5)),
            Object(2; scale=:Leaf, status=Status(Gₛ=0., cam_fixation=1.,
                cam_release=release, A_sc=0.25, R_dv=0.5)),
        )
        return CompositeModel(leaves...; applications=(
            ModelSpec(kinetics; name=:kinetics, on=Many(scale=:Leaf)),
            ModelSpec(cam; name=:storage, on=Many(scale=:Leaf))),
            environment=(duration=Second(dt),))
    end
    cpu = run!(response_scene(); steps=length(seconds), outputs=:all)
    gpu = run!(response_scene(); steps=length(seconds), outputs=:all, executor, performance=true)
    @test gpu_batches(gpu) == 2 * length(seconds)
    check_device(ext, gpu, :kinetics)
    check_device(ext, gpu, :storage)
    rows = collect_outputs(gpu; sink=nothing)
    refs = collect_outputs(cpu; sink=nothing)
    @test length(rows) == length(refs) == 2 * 7 * length(seconds)
    for (a,b) in zip(refs, rows)
        @test (a.object_id, a.timestep, a.variable) == (b.object_id, b.timestep, b.variable)
        @test isapprox(a.value, b.value; atol=1e-7, rtol=2e-6)
    end
    at(i,t,k) = only(r.value for r in rows if r.timestep == t && r.object_id == i && r.variable == k)
    for i in 1:2
        previous = cam.initial
        target, τ = i == 1 ? (0.3, kinetics.opening_s) : (0., kinetics.closing_s)
        for (t,dt) in enumerate(seconds)
            stock = at(i,t,:malate)
            @test stock - previous ≈ dt * (at(i,t,:A) - at(i,t,:carbon_gain)) atol=1e-5
            previous = stock
            expected = target + (kinetics.initial_gs - target) * exp(-sum(seconds[1:t]) / τ)
            @test at(i,t,:Gₛ_dynamic) ≈ expected rtol=2e-6
        end
    end
    @test at(1,3,:malate) == at(1,4,:malate) == Float32(cam.capacity)
    @test at(2,3,:malate) == at(2,4,:malate) == 0.
    for dt in (1, 11)
        sim = run!(response_scene(; dt); executor)
        @test final_state(sim, 1).malate ≈ min(cam.capacity, 50. + dt*9.) rtol=2e-6
        @test final_state(sim, 2).Gₛ_dynamic ≈ 0.1 * exp(-dt / kinetics.closing_s) rtol=2e-6
    end
    # A CPU update can resume from the rounded, full device stock.
    state = Status(; PSE.outputs_(cam)..., cam_fixation=2., cam_release=0., A_sc=0., R_dv=0.)
    state.malate = at(1,4,:malate)
    run!(cam, state, (duration=Second(1),))
    @test state.malate == cam.capacity
    @test state.A == 0.
    @test_throws ArgumentError run!(response_scene(target=-0.1); executor)
    @test_throws ArgumentError run!(response_scene(release=-0.1); executor)
end
