module HydraulicReferenceTests

using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo
const PB = PlantBiophysics

@testset "Leaf and plant water balances" begin
    @testset "Absolute mass and molar fluxes" begin
        # 44.1 J m⁻² s⁻¹ / 2.45 MJ kg⁻¹ = 18 mg m⁻² s⁻¹ = 1 mmol m⁻² s⁻¹.
        # Check each direction independently, since two reversed conversions
        # still pass a round trip.
        for T in (Float32, Float64)
            E = PB.λE_to_E(T(44.1), T(2.45e6), T(0.018))
            energy = PB.E_to_λE(T(0.001), T(2.45e6), T(0.018))
            @test E isa T && E ≈ T(0.001)
            @test energy isa T && energy ≈ T(44.1)
        end
    end

    weather = Atmosphere(T=25.0, Wind=1.0, P=101.3, Rh=0.6, duration=Hour(1))
    @testset "Stomata and parallel water pathway" begin
        stomata = CuticularConductance(ConstantGs(Gₛ=0.1); gcw=0.002, co2_ratio=10)
        @test isempty(PlantSimEngine.inputs_(stomata))
        scene = CompositeModel(stomata; environment=weather)
        run!(scene; constants=Constants(Gsc_to_Gsw=1.75))
        leaf = only(model_objects(scene)).status
        @test leaf.Gₛ ≈ 0.1
        @test leaf.Gₗw ≈ 0.177
        @test PB.cuticular_co2_conductance(stomata) ≈ 0.0002
        @test_throws ArgumentError CuticularConductance(stomata)

        # Duursma & Medlyn (2012), Eq. 3, at zero and reference potential.
        tuzet = Tuzet(0, 6, -1.5, 2, 40)
        @test tuzet.gs_min == Medlyn(0, 6).gs_min == 0.001
        @test eltype(Tuzet(g0=0f0, g1=6f0, Ψᵥ=-1.5f0, sf=2f0, Γ=40f0)) == Float32
        @test eltype(Medlyn(g0=0f0, g1=6f0)) == Float32
        @test gs_closure(tuzet, (Cₛ=400., Ψₗ=0.), weather) ≈ 6 / 360
        @test gs_closure(tuzet, (Cₛ=400., Ψₗ=-1.5), weather) ≈ (6 / 360) * (1 + exp(-3)) / 2
    end

    @testset "Closed surface and boundary-layer conversion" begin
        constants = Constants(Gbₕ_to_Gbₕ₂ₒ=1.25)
        function solve(Gₗw)
            scene = CompositeModel(Monteith(maxiter=100, ΔT=1e-6), ConstantA(0.0);
                status=Status(; Ra_SW_f=110.0, sky_fraction=2.0, d=0.03, Gₗw),
                environment=weather)
            run!(scene; constants)
            return only(model_objects(scene)).status
        end
        closed = solve(0.0)
        @test isfinite(closed.Tₗ) && closed.iter < 100
        @test closed.λE == 0
        @test closed.H == closed.Rn

        # Schymanski & Or (2017), Eq. 22. Two heat-exchanging faces,
        # one vapour-exchanging face, with independently prescribed gbw/gbh.
        open_leaf = solve(0.15)
        r_surface = weather.P * 1000 / (constants.R * (weather.T - constants.K₀) * 0.15)
        γ_app = 2 * weather.γ * (1 / 1.25 + r_surface * open_leaf.Gbₕ)
        expected = (weather.Δ * open_leaf.Rn +
            2 * weather.ρ * constants.Cₚ * weather.VPD * open_leaf.Gbₕ) / (weather.Δ + γ_app)
        @test open_leaf.λE ≈ expected
        @test open_leaf.H ≈ open_leaf.Rn - expected
    end
end

end # module
