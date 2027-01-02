module StomatalDynamicsTests

using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo

@testset "Stomatal relaxation with asymmetric time constants" begin
    for T in (Float32, Float64)
        m = StomatalDynamics(opening_s=T(60), closing_s=T(120), initial_gs=T(0.02))
        s = Status(Gₛ=T(0.22), Gₛ_dynamic=m.initial_gs, Gₛw_dynamic=zero(T))
        constants = Constants(Gsc_to_Gsw=1.6)
        @test eltype(m) == T
        run!(m, s, (duration=Minute(1),), constants, nothing)
        @test s.Gₛ_dynamic isa T
        @test s.Gₛ_dynamic ≈ T(0.22 - 0.20 / exp(1))
        @test s.Gₛw_dynamic ≈ T(1.6) * s.Gₛ_dynamic
        @test s.Gₛ == T(0.22)
        previous = s.Gₛ_dynamic
        s.Gₛ = zero(T)
        run!(m, s, (duration=60,), constants, nothing)
        @test s.Gₛ_dynamic ≈ previous * exp(T(-0.5))
        @test 0 < s.Gₛ_dynamic < previous
        run!(m, s, (duration=Hour(1),), constants, nothing)
        @test s.Gₛ_dynamic > 0
    end

    @test_throws ArgumentError StomatalDynamics(opening_s=0, closing_s=60, initial_gs=0.1)
    @test_throws ArgumentError StomatalDynamics(opening_s=30, closing_s=Inf, initial_gs=0.1)
    @test_throws ArgumentError StomatalDynamics(opening_s=30, closing_s=60, initial_gs=-0.1)
    m = StomatalDynamics(opening_s=300, closing_s=600, initial_gs=0.02)
    @test PlantSimEngine.Authoring.validate_model(m).valid
    @test Tuple(environment_inputs(m)) == (:duration,)
    s = Status(Gₛ=-0.1, Gₛ_dynamic=m.initial_gs, Gₛw_dynamic=0.0)
    @test_throws ArgumentError run!(m, s, (duration=Minute(1),), Constants(), nothing)
    s.Gₛ = 0.2
    @test_throws ArgumentError run!(m, s, nothing, Constants(), nothing)
    @test s.Gₛ_dynamic == m.initial_gs

    @testset "Scheduled state per leaf, independent of step subdivision" begin
        for (dt, n) in ((Minute(1), 5), (Minute(5), 1))
            scene = CompositeModel(
                Object(:opening; scale=:Leaf, status=Status(Gₛ=0.22)),
                Object(:closing; scale=:Leaf, status=Status(Gₛ=0.01));
                applications=(ModelSpec(m; name=:kinetics, on=Many(scale=:Leaf)),),
                environment=[(duration=dt,) for _ in 1:n],
            )
            samples = collect_outputs(run!(scene; steps=n, outputs=:all); sink=nothing)
            endpoint(id) = only(r.value for r in samples if r.object_id == id &&
                r.variable == :Gₛ_dynamic && r.timestep == n)
            @test endpoint(:opening) ≈ 0.22 - 0.20 / exp(1)
            @test endpoint(:closing) ≈ 0.01 + 0.01 / exp(0.5)
        end
    end

    @testset "One update after each coupled energy solve" begin
        weather = Weather([Atmosphere(T=25.0, Wind=1.0, Rh=0.6, P=101.3,
            Ri_PAR_f=par, Ri_NIR_f=par, duration=Minute(1)) for par in (10.0, 300.0, 10.0)])
        on = One(id=:leaf)
        target_gs = One(within=Self(), application=:energy_balance, var=:Gₛ, policy=HoldLast())
        scene = CompositeModel(
            Object(:leaf; scale=:Leaf, status=Status(sky_fraction=1.0, d=0.03));
            applications=(
                ModelSpec(ConstantAbsorption(0.8, 0.2); on),
                ModelSpec(Monteith(maxiter=50); on, name=:energy_balance),
                ModelSpec(Fvcb(); on), ModelSpec(Medlyn(0.01, 5.5); on),
                ModelSpec(m; on, inputs=(Gₛ=target_gs,)),
            ), environment=weather,
        )
        samples = collect_outputs(run!(scene; steps=3, outputs=:all); sink=nothing)
        value(t, var) = only(r.value for r in samples if r.timestep == t && r.variable == var)
        previous = m.initial_gs
        for t in 1:3
            target = value(t, :Gₛ)
            τ = target > previous ? m.opening_s : m.closing_s
            previous = target + (previous - target) * exp(-60 / τ)
            @test value(t, :Gₛ_dynamic) ≈ previous
            @test value(t, :Gₛw_dynamic) ≈ previous * Constants().Gsc_to_Gsw
            @test value(t, :iter) < 50
        end
        @test value(2, :Gₛ) > value(2, :Gₛ_dynamic)
        @test value(3, :Gₛ) < value(3, :Gₛ_dynamic)
    end
end

end
