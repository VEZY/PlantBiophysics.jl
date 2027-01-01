module CAMCarbonBalanceTests

using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo

# Supply two idealised CAM phases. The budget model itself has no clock
# for switching physiological phases.
PlantSimEngine.@process "cam_forcing_fixture" verbose=false
struct CAMForcing <: AbstractCam_Forcing_FixtureModel end
PlantSimEngine.inputs_(::CAMForcing) = NamedTuple()
PlantSimEngine.environment_inputs_(::CAMForcing) = (night=false,)
PlantSimEngine.outputs_(::CAMForcing) = (cam_fixation=0.0, cam_release=0.0, A_sc=0.0, R_dv=0.0)
function PlantSimEngine.variable_contracts_(::CAMForcing)
    rate = PlantSimEngine.VariableContract(unit=:micromol_co2, basis=:surface_area,
        temporal=:second, aggregation=:rate, extent=:intensive)
    return (cam_fixation=rate, cam_release=rate, A_sc=rate, R_dv=rate)
end
function PlantSimEngine.run!(::CAMForcing, status, env, constants, context)
    status.cam_fixation = env.night ? 2.5 : 0.0
    status.R_dv = env.night ? 0.5 : 0.0
    status.cam_release = env.night ? 0.0 : 2.5
    status.A_sc = 0.0
    return nothing
end

function cam_step(m, fix, release, direct, resp; duration=10, stock=m.initial)
    s = Status(; PlantSimEngine.outputs_(m)..., cam_fixation=fix,
        cam_release=release, A_sc=direct, R_dv=resp)
    s.malate = stock
    run!(m, s, (duration=duration,), Constants(), nothing)
    return s
end

@testset "CAM carbon balance" begin
    for T in (Float32, Float64)
        m = CAMCarbonBalance(capacity=T(100), initial=T(90))
        @test eltype(m) == T
        # 10 s of net storage at 3 would exceed the remaining 10 µmol.
        full = cam_step(m, T(4), T(1), T(0.25), T(0.5))
        @test full.malate === T(100)
        @test full.A_sv === T(1.5)
        @test full.A_vc === T(1)
        @test full.A === T(1.75)
        @test full.carbon_gain === T(0.75)
        # Only the initial 5 µmol are available for release.
        empty = cam_step(m, T(0), T(3), T(0.5), T(0); stock=T(5))
        @test iszero(empty.malate)
        @test empty.A_vc == T(0.5)
        @test empty.A == T(0.5)
        @test empty.carbon_gain == T(1)
        # Without storage space, untrapped respiratory CO₂ escapes.
        dark = cam_step(m, T(4), T(0), T(0), T(0.5); stock=m.capacity)
        @test dark.A == dark.carbon_gain == T(-0.5)
        @test dark.malate == m.capacity
    end

    @test_throws ArgumentError CAMCarbonBalance(capacity=0)
    @test_throws ArgumentError CAMCarbonBalance(capacity=Inf)
    @test_throws ArgumentError CAMCarbonBalance(capacity=10, initial=11)
    @test_throws ArgumentError CAMCarbonBalance(capacity=10, initial=-1)
    m = CAMCarbonBalance(capacity=108_000)
    @test PlantSimEngine.Authoring.validate_model(m).valid
    @test_throws ArgumentError cam_step(m, -1.0, 0.0, 0.0, 0.0)
    @test_throws ArgumentError cam_step(m, 0.0, -0.1, 0.0, 0.0)
    @test_throws ArgumentError cam_step(m, 0.0, 0.0, Inf, 0.0)
    @test_throws ArgumentError cam_step(m, 0.0, 0.0, 0.0, -0.1)
    @test_throws ArgumentError cam_step(m, 0.0, 0.0, 0.0, 0.0; stock=-1.0)
    @test cam_step(m, 0.0, 0.0, -0.25, 0.0).A == -0.25
    @test cam_step(m, 1.0, 0.0, 0.0, 0.0; duration=Minute(2)).malate == 120

    @testset "Two 24 h cycles starting at dusk" begin
        weather = [(duration=Hour(1), night=mod(h, 24) < 12) for h in 0:47]
        scene = CompositeModel(CAMForcing(), m; environment=weather)
        rows = collect_outputs(run!(scene; steps=48, outputs=:all); sink=nothing)
        value(t, v) = only(r.value for r in rows if r.timestep == t && r.variable == v)
        previous = m.initial
        for t in 1:48
            night = weather[t].night
            stock = value(t, :malate)
            @test 0 <= stock <= m.capacity
            @test value(t, :A) == (night ? 2.0 : 0.0)
            @test value(t, :A_vc) == (night ? 0.0 : 2.5)
            @test stock - previous == 3600 * (value(t, :A) - value(t, :carbon_gain))
            previous = stock
        end
        @test value(12, :malate) == value(36, :malate) == m.capacity
        @test value(24, :malate) == value(48, :malate) == 0
        # Internal release during the two light periods is never added to A.
        @test 3600 * sum(value(t, :A) for t in 1:48) == 172_800
        @test 3600 * sum(value(t, :carbon_gain) for t in 1:48) == 172_800
    end
end

end
