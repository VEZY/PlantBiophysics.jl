module BuckleyTests

using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo

function conductance(model; A=10.0, Am=20.0, D=1.0, P=100.0)
    state = Status(A=A, Aₘ=Am, Dₗ=D, Gₛ=zero(model.b0), Gₗw=zero(model.b0))
    run!(model, state, (P=P,), Constants(Gsc_to_Gsw=1.6), nothing)
    return state
end

@testset "Buckley et al. (2026) with prescribed carbon exchange" begin
    # Independent reference from gasxNEW in main functions.R, lines 46–189,
    # https://github.com/TomBuckleyLab/stomatal-model-GCB/blob/v1.0/main%20functions.R
    # gasxNEW(I, 425, T, dw, psi, 75, 125, .5, .99, 3, -2, .02, .3)
    # augmented to report K (after viscosity correction) and J/4 - Rd.
    # First three rows I = 0, 100, 1000 at 25 °C. Last row I = 800 at 30 °C.
    for (K, ψ, dw, A, Am, expected) in (
        (3.010685729805816, 0., 10., -0.5032952900921795, -0.5032952900921795, 0.011765524686225205),
        (3.010685729805816, 0., 10., 4.912969456718446, 7.20046083308032, 0.08831878781374002),
        (3.010685729805816, 0., 10., 18.058180914561287, 30.503563660436047, 0.27607181766737654),
        (3.354413726020872, -1.2, 20., 13.258143709109557, 39.12284425413206, 0.10160968326826442),
    )
        m = Buckley(Emax_mmol=K * (ψ + 2), p_nmol=K / 0.02, b0=0.3)
        s = conductance(m; A, Am, D=dw * 0.1)
        @test s.Gₗw ≈ expected rtol=1e-12
        @test s.Gₛ ≈ expected / 1.6 rtol=1e-12
    end

    m = Buckley(Emax_mmol=6, p_nmol=150, b0=0.3)
    @test PlantSimEngine.Authoring.validate_model(m).valid
    # b × Δw = p, hence transpiration must be exactly Emax/2 (Eq. 5).
    scene = CompositeModel(m; status=Status(A=5.3, Aₘ=20.0, Dₗ=0.8),
        environment=(P=80.0, duration=Minute(1)))
    run!(scene)
    out = only(model_objects(scene)).status
    @test out.Gₗw ≈ 0.3
    @test out.Gₛ ≈ 0.3 / Constants().Gsc_to_Gsw
    @test conductance(m; A=0., Am=0., D=0.).Gₗw ≈ 0.012
    @test conductance(m; D=2.).Gₗw < conductance(m; D=1.).Gₗw
    @test conductance(m; A=12.).Gₗw < conductance(m; A=10.).Gₗw
    @test iszero(conductance(Buckley(Emax_mmol=6, p_nmol=150, b0=0); A=-1., Am=-1.).Gₗw)
    @test iszero(conductance(Buckley(Emax_mmol=0, p_nmol=150, b0=.3)).Gₗw)
    m32 = Buckley(Emax_mmol=6f0, p_nmol=150f0, b0=0.3f0)
    @test eltype(m32) === Float32
    @test conductance(m32; A=5.3f0, Am=20f0, D=1f0, P=100f0).Gₗw ≈ 0.3f0

    @test_throws ArgumentError Buckley(Emax_mmol=-1, p_nmol=150, b0=0.3)
    @test_throws ArgumentError Buckley(Emax_mmol=6, p_nmol=0, b0=0.3)
    @test_throws ArgumentError Buckley(Emax_mmol=6, p_nmol=150, b0=NaN)
    @test_throws ArgumentError conductance(m; D=-0.1)
    @test_throws ArgumentError conductance(m; P=0.)
    @test_throws ArgumentError conductance(m; A=30.)
    @test_throws ArgumentError gs_coupling(m, out, (P=100.,))
end

end
