module FitAndRespirationReviewTests

using Test, PlantBiophysics
using PlantBiophysics.PlantSimEngine

@testset "Transport capacities hidden at the initial guesses" begin
    fit = PlantSimEngine.Evaluation.fit
    # At 25 °C these observations are entirely Rubisco limited for Vcmax=30.
    # Both starts (200 and 110) instead predict electron limitation everywhere.
    ci = [300.0, 350.0, 400.0, 450.0]
    km = 404.9 * (1 + 210 / 278.4)
    observed = @. 30 * (ci - 42.75) / (ci + km) - 0.8
    curve = (Tₗ=fill(25.0, 4), aPPFD=fill(1500.0, 4), Cᵢ=ci, A=observed)
    model = FvcbMarquez(base=Fvcb(VcMaxRef=200.0, JMaxRef=100.0, RdRef=0.8))
    result = fit(model, curve; JMaxRef_bound=(100.0, 100.0), RdRef_bound=(0.8, 0.8))
    @test result.VcMaxRef ≈ 30.0 rtol=1e-5

    # A saturated plateau provides a separate oracle, A = 3 TPU - Rd.
    plateau = merge(curve, (Cᵢ=ci .+ 500, A=fill(17.2, 4)))
    result = fit(FvcbMarquez, plateau; TPURef=100.0, VcMaxRef_bound=(200.0, 200.0),
        JMaxRef_bound=(200.0, 200.0), RdRef_bound=(0.8, 0.8))
    @test result.TPURef ≈ 6.0 rtol=1e-5

    # The same curve cannot identify Vcmax when the bounds exclude its regime.
    @test_throws ArgumentError fit(model, curve; VcMaxRef_bound=(110.0, 300.0),
        JMaxRef_bound=(100.0, 100.0), RdRef_bound=(0.8, 0.8))
end

@testset "Q10 input precision and molar conversion" begin
    m = Q10MaintenanceRespiration(Q10=Float16(2), Mr=Float16(1 / 256),
        T_ref=Float16(25), P_alive=Float16(0.5))
    status = Status(structural_mass_gDM=Float16(512), organ_temperature_C=Float16(25),
        Rm_gCH2O_per_day_at_T=Float16(0), Rm_CO2_umol_s=Float16(0))
    run!(m, status, nothing)
    @test status.Rm_gCH2O_per_day_at_T == 1
    @test status.Rm_CO2_umol_s ≈ 1e6 / 30.026 / 86400 rtol=0.002
    @test_throws ArgumentError Q10MaintenanceRespiration(Q10=2.0, Mr=0.002,
        T_ref=-273.15f0, P_alive=1.0)
    @test_throws ArgumentError run!(m, (structural_mass_gDM=1, organ_temperature_C=-273.15f0), nothing)
end

end
