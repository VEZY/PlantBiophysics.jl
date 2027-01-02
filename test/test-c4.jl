module C4RawTests

using Test, Dates, CSV, PlantBiophysics
using PlantBiophysics.PlantSimEngine
using PlantBiophysics.PlantMeteo

function assimilation(m=C4Raw(); light=1700.0, Ci=250.0, T=25.0, P=100.0)
    status = Status(Cᵢ=Ci, Tₗ=T, aPPFD=light, A=NaN)
    PlantSimEngine.run!(m, status, (P=P,))
    return status.A
end

# Independent check at 25 °C and 1 bar. Balance the source and sink directly
# in bundle sheath CO₂ partial pressure, without solving for A analytically.
function reference_rates(Ci, light)
    function balance(supply, capacity, K)
        lo, hi = 0.0, 100_000.0
        Γ = 0.0003817 * 210_000
        sink(Cbs) = capacity * (Cbs - Γ) / (Cbs + K) - 0.4
        source(Cbs) = supply - 0.003 * (Cbs - Ci) - 0.2
        @assert source(lo) > sink(lo) && source(hi) < sink(hi)
        for _ in 1:60
            mid = (lo + hi) / 2
            if source(mid) > sink(mid)
                lo = mid
            else
                hi = mid
            end
        end
        return sink((lo + hi) / 2)
    end
    Ac = balance(min(200 * Ci / (Ci + 82), 80), 40, 1210 * (1 + 210 / 292))
    # Eqs. 31 and 34–37. Direct quadratic for J, absorbed light times
    # (1 - 0.15) × (1 - 0.3)/(2 - 0.3) = 0.35.
    I₂ = light * 0.35
    Jmax = 400 * exp(-((25 - 43) / 26)^2)
    J = (Jmax + I₂ - sqrt((Jmax + I₂)^2 - 2.8 * Jmax * I₂)) / 1.4
    ATP = 2.7 * J / 2.8
    Aj = balance(0.4 * ATP / 2, 0.6 * ATP / 3, 7 * 0.0003817 * 210_000 / 3)
    return Ac, Aj
end

@testset "C₄ assimilation at prescribed intercellular CO₂" begin
    scene = CompositeModel(C4Raw();
        status=Status(Tₗ=25.0, aPPFD=1700.0, Cᵢ=250.0),
        environment=(P=100.0, duration=Hour(1)))
    run!(scene)
    @test only(model_objects(scene)).status.A ≈ 34.62990838839925

    @testset "Independent gas balances" begin
        for Ci in (0.0, 10.0, 50.0, 250.0, 600.0), light in (1.0, 80.0, 1700.0)
            Ac, Aj = reference_rates(Ci, light)
            @test assimilation(; Ci, light) ≈ min(Ac, Aj) atol=1e-10
        end
        @test assimilation(C4Raw(Vpr=10)) ≈ 8.464355577458182
        @test assimilation(C4Raw(gbs=0.018)) ≈ 23.730144112596978
        @test assimilation(light=0.0, Ci=0.0) ≈ -0.4
        @test -0.4 < assimilation(light=1.0) < 0
    end

    @testset "Pressure, temperature and precision" begin
        # Independent pressure-space balances using R=8.314 J mol⁻¹ K⁻¹.
        @test assimilation(Ci=120.0, P=86.5, T=31.0, light=1260.0) ≈ 39.57238017667583
        @test assimilation(T=10.0) ≈ 7.199523228626188
        model = C4Raw(VcMaxRef=40f0)
        @test eltype(model) === Float32
        state = Status(Cᵢ=250f0, Tₗ=25f0, aPPFD=1700f0, A=NaN32)
        PlantSimEngine.run!(model, state, (P=100f0,), PlantMeteo.Constants{Float32}())
        @test state.A ≈ 34.62991f0
    end

    @testset "Finite mesophyll conductance" begin
        @test C4Raw().gmRef == Inf
        @test assimilation(C4Raw(gmRef=Inf)) == assimilation()
        for (P, T) in ((100.0, 25.0), (86.5, 31.0))
            Ci = 40.0
            A = assimilation(C4Raw(gmRef=1.0); Ci, P, T)
            gm = exp(49_800 / 8.314 * (1 / 298.15 - 1 / (T + 273.15)))
            Cm = Ci - A / (gm * P / 100)
            @test 0 < Cm < Ci
            @test A ≈ assimilation(; Ci=Cm, P, T) atol=1e-10
            @test A < assimilation(; Ci, P, T)
        end
        @test assimilation(C4Raw(gmRef=1.0); Ci=0.0, light=0.0) ≈ -0.4
    end

    @testset "Domains" begin
        @test_throws ArgumentError C4Raw(gmRef=0.0)
        @test_throws ArgumentError C4Raw(gmRef=NaN)
        @test_throws ArgumentError C4Raw(gbs=0.0)
        @test_throws ArgumentError C4Raw(fcyc=1.0)
        @test_throws ArgumentError C4Raw(VcMaxRef=NaN)
        @test_throws ArgumentError assimilation(P=0)
        @test_throws ArgumentError assimilation(light=-1)
        @test_throws ArgumentError assimilation(Ci=-1)
        @test_throws ArgumentError assimilation(T=NaN)
    end
end

function coupled(stomata; light=1700.0, Cs=400.0, model=C4())
    weather = Atmosphere(T=25.0, P=100.0, Rh=0.6, Wind=1.0, duration=Hour(1))
    scene = CompositeModel(model, stomata;
        status=Status(aPPFD=light, Tₗ=25.0, Cₛ=Cs, Dₗ=1.0, Ψₗ=-0.5),
        environment=weather)
    run!(scene)
    return only(model_objects(scene)).status
end

@testset "C₄ gas exchange and energy balance" begin
    laws = (ConstantGs(Gₛ=0.15), Medlyn(g0=0.02, g1=3.0),
        Tuzet(g0=0.02, g1=5.0, Ψᵥ=-1.5, sf=2.0, Γ=10.0))
    for law in laws
        # Light compensation at Cₛ = Cᵢ = 400 from the independent balances.
        compensation = 9.380307607310976
        for gmRef in (Inf, 1.0), light in (0.0, compensation - 0.001, compensation, compensation + 0.001, 1700.0)
            base = C4Raw(; gmRef)
            s = coupled(law; light, model=C4(base))
            @test s.A ≈ s.Gₛ * (s.Cₛ - s.Cᵢ) atol=1e-10
            @test s.A ≈ assimilation(base; Ci=s.Cᵢ, light) atol=1e-10
            @test s.Gₗw ≈ PlantMeteo.Constants().Gsc_to_Gsw * s.Gₛ
            @test s.C꜀ > s.Cᵢ >= 0
            if light == compensation
                @test abs(s.A) < 1e-10
            elseif light < compensation
                @test s.A < 0 && s.Cᵢ > s.Cₛ
            else
                @test s.A > 0 && s.Cᵢ < s.Cₛ
            end
        end

        energy = Monteith(maxiter=100, ΔT=1e-7)
        weather = Atmosphere(T=25.0, Wind=1.0, P=100.0, Rh=0.6,
            Cₐ=400.0, duration=Hour(1))
        base = C4Raw(gmRef=1.0)
        scene = CompositeModel(energy, C4(base), law;
            status=Status(aPPFD=800.0, Ra_SW_f=240.0, d=0.03, sky_fraction=1.0, Ψₗ=-0.5),
            environment=weather)
        run!(scene)
        s = only(model_objects(scene)).status
        @test s.iter < energy.maxiter
        @test s.H + s.λE ≈ s.Rn
        @test s.C꜀ > s.Cᵢ > 0
        @test s.A ≈ assimilation(base; Ci=s.Cᵢ, T=s.Tₗ, light=800.0) atol=1e-9
    end
    # Eq. 12 evaluated independently for the enzyme-limited state.
    s = coupled(laws[1])
    @test s.C꜀ ≈ s.Cᵢ + (80 - s.A - 0.2) / 0.003
    s = coupled(laws[1]; model=C4(gmRef=1.0))
    @test s.C꜀ ≈ s.Cᵢ - s.A + (80 - s.A - 0.2) / 0.003
    floor_trial = coupled(Medlyn(g0=0.0, g1=3.0, gs_min=0.005); light=0.0)
    @test floor_trial.Gₛ ≈ 0.005
    @test floor_trial.Cᵢ ≈ 480.0
    @test_throws DomainError coupled(ConstantGs(Gₛ=0.0); light=0.0)
    @test_throws ArgumentError coupled(CuticularConductance(laws[2]))
    @test_throws ArgumentError coupled(Medlyn(g0=-0.001, g1=3.0))
end

@testset "PhotoGEA C₄ curves without species-specific fitting" begin
    # Independent reference statistics from the source and sink balances.
    # The published measurements supply Ci and absorbed photon flux directly.
    data = CSV.File(joinpath(@__DIR__, "inputs", "evaluation", "c4_photogea_2022.csv"))
    @test length(data) == 24
    for (species, gmRef, rmse, bias) in (
        ("maize", Inf, 13.599763745651094, 7.818814558865469),
        ("maize", 1.0, 6.659041040420853, 3.1134125352154527),
        ("sorghum", Inf, 13.34017201757503, 1.0320537519704043),
        ("sorghum", 1.0, 8.83464975618703, -3.6463860550553484))
        m = C4Raw(; gmRef)
        errors = [assimilation(m; Ci=r.Ci, T=r.Tleaf, P=r.Pa, light=r.Qabs) - r.A
                  for r in data if r.species == species]
        @test length(errors) == 12
        @test sqrt(sum(abs2, errors) / length(errors)) ≈ rmse atol=1e-8
        @test sum(errors) / length(errors) ≈ bias atol=1e-8
    end
end

end
