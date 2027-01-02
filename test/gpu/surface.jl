function organ_scene(; n=8)
    organs = [Object(i; scale=:Fruit, status=Status(Ra_SW_f=mod1(i,4)*85.,
        Ri_LW_f=410., Gbₕ=0.01, water_input=iseven(i) ? 0.02 : 0.)) for i in 1:n]
    m = SurfaceEnergy(water_capacity=0.1, initial_water=0.01,
        heat_capacity=3500., initial_temperature=24.)
    meteo = Weather([Atmosphere(T=25., Rh=rh, Wind=1., duration=Minute(5)) for rh in (0.5, 0.8, 0.6)])
    return CompositeModel(organs...;
        applications=(ModelSpec(m; name=:energy, on=Many(scale=:Fruit)),),
        environment=meteo)
end

@testset "Stored liquid water and heat on $driver" begin
    cpu = run!(organ_scene(); steps=3, outputs=:all)
    gpu = run!(organ_scene(); steps=3, outputs=:all,
        executor=PSE.GPU(driver; strict=true), performance=true)
    @test gpu_batches(gpu) == 3
    ext = Base.get_extension(PlantBiophysics, :PlantBiophysicsKernelAbstractionsExt)
    check_device(ext, gpu, :energy)
    ref = collect_outputs(cpu; sink=nothing)
    values = collect_outputs(gpu; sink=nothing)
    @test length(values) == length(ref) == 8*8*3
    for (a,b) in zip(ref,values)
        @test (a.object_id, a.timestep, a.variable) == (b.object_id,b.timestep,b.variable)
        atol = a.variable in (:surface_water,:evaporation,:runoff) ? 2e-6 :
            a.variable === :organ_temperature_C ? 2e-4 : 0.004
        @test a.value ≈ b.value atol=atol
    end

    # A single second of heating gives only 0.0025 °C. Computing heat
    # storage by subtracting two Float32 temperatures breaks energy closure.
    air = Atmosphere(T=25., Rh=0.5, Wind=1., duration=Second(1))
    organ = SurfaceEnergy(water_capacity=0., heat_capacity=60_000., initial_temperature=25.)
    scene = CompositeModel(organ; environment=air,
        status=Status(Ra_SW_f=150., Ri_LW_f=black_body(25.), Gbₕ=0.))
    result = run!(scene; executor=PSE.GPU(driver; strict=true), performance=true)
    @test gpu_batches(result) == 1
    s = only(model_objects(scene)).status
    @test s.organ_temperature_C ≈ 25.0025 atol=3e-6
    @test s.heat_storage ≈ s.Rn atol=0.001
end
