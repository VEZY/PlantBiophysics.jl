module SteadyLeafEnergyTests

using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo
import CSV

# Substitute the paper's saturation law (B5) only in the reference calculation.
struct ChamberSaturation
    slope::Float64
end
PlantBiophysics._leaf_esat(x::ChamberSaturation, T) =
    0.611 * exp(x.slope * (1 / 273 - 1 / (T + 273.15)))

@testset "Schymanski and Or (2017), chamber solutions" begin
    data = joinpath(@__DIR__, "..", "docs", "src", "data", "schymanski_et_al_2017")
    for (figure, n) in (("6a", 14), ("8a", 9), ("8b", 10))
        rows = CSV.File(joinpath(data, "results1_$(figure).csv"))
        @test length(rows) == n
        temperature_error = latent_error = 0.0
        for r in rows
            env = (T=r.T_a - r.T0, P=r.P_a / 1000, e=r.P_wa / 1000, ρ=r.rho_a, λ=r.lambda_E)
            gb = r.h_c / (r.rho_a * r.c_pa)
            c = Constants(Cₚ=float(r.c_pa), σ=r.sigm, R=r.R_mol, Mₕ₂ₒ=r.M_w,
                Gbₕ_to_Gbₕ₂ₒ=r.g_bw / gb)
            m = SteadyLeafEnergy(ε=r.epsilon_l)
            s = Status(; PlantSimEngine.outputs_(m)..., Ra_SW_f=r.R_s,
                Ri_LW_f=r.a_sh * r.sigm * r.T_w^4, Gbₕ=gb,
                Gₗw=ms_to_mol(r.g_sw, env.T, env.P, c.R, c.K₀))
            run!(m, s, env, c, ChamberSaturation(r.lambda_E * r.M_w / r.R_mol))
            @test s.Tₗ ≈ r.T_l - r.T0 atol=1e-8
            @test s.Ra_LW_f ≈ -r.R_ll atol=1e-7
            @test s.H ≈ r.H_l atol=1e-7
            @test s.λE ≈ r.E_l atol=1e-7
            # The production model uses PlantMeteo.e_sat.
            run!(m, s, env, c, nothing)
            @test s.Rn ≈ s.H + s.λE atol=1e-8
            @test s.Tₗ ≈ r.T_l - r.T0 atol=0.1
            @test s.λE ≈ r.E_l atol=7.0
            if figure == "6a"
                temperature_error += abs(s.Tₗ + r.T0 - r.Tlmeas)
                latent_error += abs(s.λE - r.Elmeas)
            end
        end
        if figure == "6a"
            # Mean absolute errors against measurements, as reported in the docs.
            @test temperature_error / n ≈ 0.54 atol=0.005
            @test latent_error / n ≈ 9.02 atol=0.005
        end
    end
end

@testset "Steady leaf exchange per one-sided area" begin
    m = SteadyLeafEnergy()
    @test PlantSimEngine.Authoring.validate_model(m).valid
    air = Atmosphere(T=25., P=101.3, Wind=1., Rh=0.6, duration=Minute(1))
    c = Constants()
    longwave = 2 * c.σ * (air.T - c.K₀)^4
    scene = CompositeModel(m; environment=air,
        status=Status(Ra_SW_f=350., Ri_LW_f=longwave, Gbₕ=0.015, Gₗw=0.25))
    run!(scene)
    s = only(model_objects(scene)).status
    @test s.Tₗ > air.T
    @test s.Ra_LW_f < 0 < s.λE
    @test s.Rn ≈ s.H + s.λE atol=1e-8

    # Two transpiring faces double only the boundary conductance.
    run!(SteadyLeafEnergy(aₛᵥ=2), s, air, c, nothing)
    gtw = 1 / (1 / mol_to_ms(0.25, air.T, air.P) + 1 / (2 * 0.015 * c.Gbₕ_to_Gbₕ₂ₒ))
    ΔC = 1000 / c.R * (e_sat(s.Tₗ) / (s.Tₗ - c.K₀) - air.e / (air.T - c.K₀))
    @test s.λE ≈ air.λ * c.Mₕ₂ₒ * gtw * ΔC

    s.Ra_SW_f, s.Gₗw = 0., 0.
    run!(m, s, air, c, nothing)
    @test s.Tₗ ≈ air.T atol=1e-8
    @test iszero(s.λE)
    s.Ra_SW_f = 1e6
    @test_throws DomainError run!(m, s, air, c, nothing)
    s.Gₗw = -0.1
    @test_throws ArgumentError run!(m, s, air, c, nothing)
    @test_throws ArgumentError SteadyLeafEnergy(aₛₕ=1, aₛᵥ=2)
    @test_throws ArgumentError SteadyLeafEnergy(ε=0.)
end

end
