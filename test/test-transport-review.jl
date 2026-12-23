using Test, Dates
using PlantBiophysics, PlantSimEngine, PlantMeteo

@testset "Transport photosynthesis reference cases" begin
    PB = PlantBiophysics
    base = Fvcb(VcMaxRef=70.0, JMaxRef=120.0, RdRef=0.6, α=0.32)
    models = (FvcbMarquez(; base), FvcbRectangularMarquez(; base),
        JohnsonBerry(; base, nL_ref=0.65, nC_ref=0.90),
        JohnsonBerryThermal(; base, nL_ref=0.65, nC_ref=0.90))
    function leaf(model, provider; light=600.0, Cs=400.0, Rh=1.0)
        env = Atmosphere(T=25.0, Wind=1.0, P=101.3, Rh=Rh, Cₐ=400.0, duration=Hour(1))
        scene = CompositeModel(model, provider;
            status=Status(aPPFD=light, Tₗ=25.0, Cₛ=Cs, Dₗ=1.0), environment=env)
        run!(scene)
        return only(model_objects(scene)).status
    end

    @testset "Light response and compensation point" begin
        @test_throws ArgumentError FvcbMarquez(base=Fvcb(O₂=-1.0))
        for photons in (119.9999999999997, 120.0, 120.0000000000003)
            @test PB.get_J(photons, 120.0, 1.0, 1.0) == min(photons, 120.0)
        end
        # At Tref, use published rate equations directly. Check both sides
        # of Γ* and both carboxylation and electron-transport limitation.
        Γ = 42.75
        Km = 404.9 * (1 + 210.0 / 278.4)
        for m in models
            b = PB._transport_biochemistry(m, 25.0)
            @test PB._transport_assimilation(m, 0.0, 0.0, b) == -base.RdRef
            for Cc in (10.0, Γ, 300.0), light in (10.0, 1500.0)
                photons = base.α * light
                capacity = base.JMaxRef
                if m isa FvcbMarquez
                    s = photons + capacity
                    J = (s - sqrt(s^2 - 4 * base.θ * photons * capacity)) / (2 * base.θ)
                else
                    J = inv(inv(photons) + inv(capacity))
                    if m isa Union{JohnsonBerry,JohnsonBerryThermal}
                        # Johnson & Berry (2021), Eqs. 15c and 30a–c.
                        demand = (3 + 7 * Γ / Cc) / (4 + 8 * Γ / Cc)
                        J /= 1 + (demand - 0.65) / 0.90
                    end
                end
                Wc = base.VcMaxRef * Cc / (Cc + Km)
                Wj = J / (4 + 8 * Γ / Cc)
                expected = min(Wc, Wj) * (1 - Γ / Cc) - base.RdRef
                @test PB._transport_assimilation(m, light, Cc, b) ≈ expected atol=1e-12
            end
        end
    end

    @testset "Thermal activation and deactivation" begin
        # Johnson, Field & Berry (2021), Fig. 4, scenario 5. Their example
        # coefficients differ from the package defaults. Convert kJ to J.
        m = JohnsonBerryThermal(; base, Cb6fMaxRef=90.0,
            Eₐb=37_000.0, Hd_eff=220_000.0, Δₛ_eff=710.0)
        R = PlantMeteo.Constants().R
        b = PB._transport_biochemistry(m, 40.0)
        activation = exp(37_000 / R * (1 / 298.15 - 1 / 313.15))
        efficiency = (1 + exp((710 - 220_000 / 298.15) / R)) /
                     (1 + exp((710 - 220_000 / 313.15) / R))
        @test b.capacity ≈ 90 * activation
        @test b.nL ≈ 0.75 * efficiency
        @test b.nC ≈ efficiency
    end

    @testset "Márquez diffusion in darkness below Γ*" begin
        # Lamour et al. (2022), Box 1, Eq. 5. Only stomatal water flux
        # enters the ternary term, even with appreciable cuticular loss.
        gcw, gcc, gs = 0.05, 0.05 / 25, 0.10
        stomata = CuticularConductance(ConstantGs(Gₛ=gs); gcw, co2_ratio=25)
        wi = PlantMeteo.e_sat(25.0) / 101.3
        ws = wi * 0.6
        gsw = PlantMeteo.Constants().Gsc_to_Gsw * gs
        Es = gsw * (wi - ws) / (1 - (wi + ws) / 2)
        expected_ci = ((gs + gcc - Es / 2) * 5 + base.RdRef) / (gs + gcc + Es / 2)
        for model in models
            s = leaf(model, stomata; light=0.0, Cs=5.0, Rh=0.6)
            @test s.A ≈ -base.RdRef atol=1e-12
            @test s.Cᵢ ≈ expected_ci
            @test s.Gₗw ≈ gsw + gcw
        end
    end

    @testset "Open branch and competing roots" begin
        # Gs = 0.01 A, k = gcc = 0, so Ci = 400 - 100 for any A > 0.
        # The closed half of the bracket must not abort the open solution.
        law = CuticularConductance(Medlyn(g0=0.0, g1=3.0, gs_min=0.0); gcw=0.0)
        s = leaf(models[2], law)
        @test s.A > 0
        @test s.Cᵢ ≈ 300.0
        @test s.Gₛ ≈ 0.01 * s.A
        @test_throws DomainError leaf(models[2], CuticularConductance(ConstantGs(Gₛ=0.0); gcw=0.0))

        # With a negative intercept, substituting Ci = 400 - A / (Gs + 0.00025)
        # into each limitation yields three physical roots. The first is on
        # the floor, the second is Rubisco-limited and the third light-limited.
        law = CuticularConductance(Medlyn(g0=-0.01, g1=2.0, gs_min=0.001))
        s = leaf(models[1], law)
        roots = (0.4324703125457985, 2.200266264580586, 13.905906411807234)
        @test s.A ≈ maximum(roots) atol=1e-10
        @test s.Cᵢ ≈ 400 - s.A / (s.Gₛ + 0.00025)
    end
end
