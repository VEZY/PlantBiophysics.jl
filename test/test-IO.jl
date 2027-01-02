@testset "read_walz()" begin
    absorptance = 0.85
    file_walz_gfs3000 = joinpath(dirname(dirname(pathof(PlantBiophysics))), "test", "inputs", "data", "P1F20129.csv")
    data_walz = read_walz(file_walz_gfs3000; abs=absorptance)
    required_names = [:Dₗ, :Cₐ, :Cᵢ, :A, :Gₛ, :Rh, :VPD, :T, :Tₗ, :P, :aPPFD]
    @test all(hasproperty(data_walz, name) for name in required_names) # All computed columns are available
    @test nrow(dropmissing(data_walz[:, required_names])) == nrow(data_walz) # No data is missing
    @test all(extrema(data_walz.T) .≈ (22.95, 28.08)) # Control that we are in °C
    @test all(extrema(data_walz.Rh) .≈ (0.3592, 0.7712)) # Control that we are in [0,1]
    @test data_walz.aPPFD[1] ≈ absorptance * (data_walz.PARtop[1] - data_walz.PARbot[1]) # Control that we are in μmol m⁻² s⁻¹
    @test isequal(
        data_walz.aPPFD,
        (data_walz.PARtop .- data_walz.PARbot) .* absorptance,
    )

    # Files without bottom PAR retain the previous calculation from PARtop.
    mktempdir() do dir
        no_bottom = joinpath(dir, "no_bottom.csv")
        walz_lines = readlines(file_walz_gfs3000)
        open(no_bottom, "w") do io
            for line in walz_lines
                fields = split(line, ';')
                deleteat!(fields, 23) # PARbot
                println(io, join(fields, ';'))
            end
        end
        data_no_bottom = read_walz(no_bottom; abs=absorptance)
        @test !hasproperty(data_no_bottom, :PARbot)
        @test isequal(data_no_bottom.aPPFD, data_no_bottom.PARtop .* absorptance)
    end
end;

@testset "read_licor6400()" begin
    absorptance = 0.85
    file_licor6400 = joinpath(dirname(dirname(pathof(PlantBiophysics))), "test", "inputs", "data", "6400.csv")
    data_licor6400 = read_licor6400(file_licor6400; abs=absorptance)
    required_names = [:Dₗ, :Cₐ, :Cᵢ, :A, :Gₛ, :Rh, :VPD, :T, :Tₗ, :P, :aPPFD]
    @test all(hasproperty(data_licor6400, name) for name in required_names) # All computed columns are available
    @test nrow(dropmissing(data_licor6400[:, required_names])) == nrow(data_licor6400) # No data is missing
    @test all(extrema(data_licor6400.T) .≈ (29.83, 29.96)) # Control that we are in °C
    @test all(extrema(data_licor6400.Rh) .≈ (0.5215, 0.6498999999999999)) # Control that we are in [0,1]
    @test data_licor6400.aPPFD[1] ≈ absorptance * data_licor6400.PARi[1] # Control that we are in μmol m⁻² s⁻¹
end;

@testset "read_licor6800()" begin
    file_licor6800 = joinpath(dirname(dirname(pathof(PlantBiophysics))), "test", "inputs", "data", "6800.csv")
    data_licor6800 = read_licor6800(file_licor6800)
    required_names = [:Dₗ, :Cₐ, :Cᵢ, :A, :Gₛ, :Rh, :VPD, :T, :Tₗ, :P, :aPPFD]
    @test all(hasproperty(data_licor6800, name) for name in required_names) # All computed columns are available
    @test nrow(dropmissing(data_licor6800[:, required_names])) == nrow(data_licor6800) # No data is missing
    @test all(extrema(data_licor6800.T) .≈ (28.98541818, 29.02936)) # Control that we are in °C
    @test all(extrema(data_licor6800.Rh) .≈ (0.6477531371, 0.6501544731)) # Control that we are in [0,1]
end;



@testset "read_ciras4()" begin
    file_ciras4 = joinpath(dirname(dirname(pathof(PlantBiophysics))), "test", "inputs", "data", "ciras4.csv")
    data_ciras4 = read_ciras4(file_ciras4)
    required_names = [:Dₗ, :Cᵢ, :A, :Gₛ, :Rh, :VPD, :T, :Tₗ, :P, :aPPFD]
    @test all(hasproperty(data_ciras4, name) for name in required_names) # All computed columns are available
    @test nrow(dropmissing(data_ciras4[:, required_names])) == nrow(data_ciras4) # No data is missing
    @test all(extrema(data_ciras4.T) .≈ (28.956522, 29.045454)) # Control that we are in °C
    @test all(extrema(data_ciras4.Rh) .≈ (0.31998449, 0.37144478)) # Control that we are in [0,1]
end;
