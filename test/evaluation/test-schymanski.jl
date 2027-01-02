const SCHYMANSKI_EVALUATION_REFERENCE = Dict(
    # Schymanski and Or (2017), figure 6a. These references use the ideal
    # enclosure and zero absorbed shortwave, unlike the 0.19.1 evaluation.
    :H => (
        n=14,
        RMSE=29.97,
        NRMSE=0.2078,
        Bias=-26.81,
        NBias=-0.1858,
        EF=0.5389,
    ),
    :LE => (
        n=14,
        RMSE=17.01,
        NRMSE=0.1019,
        Bias=-4.59,
        NBias=-0.0275,
        EF=0.8956,
    ),
    :Tl => (
        n=14,
        RMSE=0.2190,
        NRMSE=0.1460,
        Bias=-0.2105,
        NBias=-0.1403,
        EF=0.7073,
    ),
)

@testset "Schymanski and Or (2017) artificial leaf" begin
    scenario = run_schymanski_evaluation()
    (; forcing, observed, simulated, reference) = scenario
    @test scenario.metadata.n_observations == 14
    @test all(iszero, forcing.shortwave)
    @test all(==(0.042), forcing.gsw_ms)
    @test all(==(295.15), reference.wall_K)
    @test all(i -> 0 <= i < scenario.metadata.maxiter, simulated.iter)

    @testset "Two-sided enclosure and energy closure" begin
        # Eq. 2 with walls at air temperature. Reusing the measured Rn_leaf
        # as shortwave would still close H + λE but fail this independent test.
        enclosure = 2 * 5.67e-8 .* (forcing.air_K .^ 4 .- (simulated.Tl .+ 273.15) .^ 4)
        @test simulated.Rn ≈ enclosure atol=1e-10
        @test simulated.Rn ≈ simulated.H .+ simulated.LE atol=1e-10
    end

    @testset "Radiometer readings and authors' numerical solution" begin
        # The observations do not close. Preserve their discrepancy instead
        # of replacing measured Rn with H + λE or the authors' calculation.
        residual = observed.H .+ observed.LE .- observed.Rn
        @test mean(residual) ≈ 58.5793 atol=1e-4
        @test mean(observed.Rn) ≈ 12.4506 atol=1e-4
        @test mean(reference.Rn) ≈ 36.9791 atol=1e-4
        @test evaluation_metrics(observed.Rn, simulated.Rn).RMSE ≈ 27.24 atol=0.1
        @test evaluation_metrics(reference.Rn, simulated.Rn).RMSE ≈ 5.03 atol=0.1
    end

    for variable in (:H, :LE, :Tl)
        metrics = evaluation_metrics(
            getproperty(observed, variable),
            getproperty(simulated, variable),
        )
        test_no_regression(
            string(variable),
            metrics,
            SCHYMANSKI_EVALUATION_REFERENCE[variable];
            relative_tolerance=0.05,
            bias_relative_tolerance=0.05,
            ef_tolerance=0.03,
        )
    end
end
