"""
Shared empirical-evaluation scenarios.

The regression tests and the documentation figure generator both include this
file so that the model setup, input filtering, and unit conversions cannot
drift apart.
"""

evaluation_leaf_status(scene) = only(model_objects(scene)).status

struct PaperForcedGs{T} <: PlantBiophysics.AbstractStomatal_ConductanceModel
    g0::T
end

PaperForcedGs() = PaperForcedGs(0.0)

# FvCB requests the closure before assimilation is initialized, so use the
# prescribed conductance as a first-iteration proxy. Once A is available,
# recover the coefficient in Gₛ = g0 + closure * A.
function PlantBiophysics.gs_closure(
    model::PaperForcedGs,
    status,
    environment=missing,
    constants=nothing,
    context=nothing,
)
    status.A < 1.0e-9 && return status.Gₛ
    return (status.Gₛ - model.g0) / status.A
end

# The analytical coupling uses the prescribed conductance, without dividing
# by an assimilation from a previous energy-balance iteration.
function PlantBiophysics.gs_coupling(::PaperForcedGs, status,
    environment=missing, constants=nothing, context=nothing)
    return (g0=status.Gₛ, slope=zero(status.Gₛ), gs_min=zero(status.Gₛ))
end

PlantSimEngine.inputs_(::PaperForcedGs) = (Gₛ=PlantSimEngine.Required(Real),)
PlantSimEngine.outputs_(::PaperForcedGs) = (Gₛ=-Inf, Gₗw=-Inf)
PlantSimEngine.variable_contracts_(::PaperForcedGs) = (
    Gₛ=PlantBiophysics.STOMATAL_CO2_CONDUCTANCE_CONTRACT,
    Gₗw=PlantBiophysics.LEAF_WATER_CONDUCTANCE_CONTRACT,
)

function PlantSimEngine.run!(
    ::PaperForcedGs,
    status,
    environment,
    constants=Constants(),
    context=nothing,
)
    status.Gₗw = gsc_to_gsw(status.Gₛ, constants.Gsc_to_Gsw)
    return nothing
end

function read_evaluation_parameters(file)
    parameters = Dict{String,Float64}()
    for line in eachline(file)
        key, value = strip.(split(line, "="; limit=2))
        parameters[key] = parse(Float64, value)
    end
    return parameters
end

"""
    run_global_evaluation()

Run the PlantBiophysics-only global Medlyn evaluation. Each of the 536
observations passing the paper's `Ca > 150 ppm` filter is evaluated exactly
once.
"""
function run_global_evaluation()
    fixture_dir = normpath(joinpath(@__DIR__, "..", "inputs", "evaluation"))
    observations = CSV.read(joinpath(fixture_dir, "medlyn_global.csv"), DataFrame)
    parameters = CSV.read(
        joinpath(fixture_dir, "medlyn_global_parameters.csv"),
        DataFrame,
    )

    n_observations = nrow(observations)
    n_parameters = nrow(parameters)
    parameter_curves_unique = allunique(parameters.curve)
    curves_match = Set(observations.curve) == Set(parameters.curve)

    filter!(row -> row.Ca > 150.0, observations)
    evaluation = leftjoin(observations, parameters; on=:curve)
    disallowmissing!(evaluation)

    constants = Constants()
    simulated_A = Vector{Float64}(undef, nrow(evaluation))
    simulated_E = similar(simulated_A)
    simulated_Gs = similar(simulated_A)
    simulated_Tl = similar(simulated_A)

    for (index, row) in enumerate(eachrow(evaluation))
        environment = Atmosphere(
            T=row.T,
            Wind=20.0,
            P=row.P,
            Rh=row.Rh,
            Cₐ=row.Ca,
            duration=Minute(1),
        )
        scene = CompositeModel(
            Monteith(aₛₕ=2, aₛᵥ=1, ε=0.95, maxiter=100),
            Fvcb(
                Tᵣ=row.Tr,
                VcMaxRef=row.VcMaxRef,
                JMaxRef=row.JMaxRef,
                RdRef=row.RdRef,
                TPURef=row.TPURef,
                α=0.425,
                θ=0.7,
            ),
            Medlyn(row.g0, row.g1);
            status=Status(
                Ra_SW_f=row.aPPFD / 4.57,
                sky_fraction=1.0,
                aPPFD=row.aPPFD,
                d=sqrt(row.area) / 100,
            ),
            environment=environment,
        )
        run!(scene; constants=constants)
        status = evaluation_leaf_status(scene)

        simulated_A[index] = status.A
        simulated_E[index] = status.λE / (environment.λ * constants.Mₕ₂ₒ) * 1000
        simulated_Gs[index] = status.Gₛ
        simulated_Tl[index] = status.Tₗ
    end

    return (
        observed=(
            A=collect(evaluation.A),
            E=collect(evaluation.E),
            Gs=collect(evaluation.Gs),
            Tl=collect(evaluation.Tl),
        ),
        simulated=(
            A=simulated_A,
            E=simulated_E,
            Gs=simulated_Gs,
            Tl=simulated_Tl,
        ),
        metadata=(
            n_observations=n_observations,
            n_parameters=n_parameters,
            parameter_curves_unique=parameter_curves_unique,
            curves_match=curves_match,
            n_evaluated=nrow(evaluation),
        ),
    )
end

"""
    run_daily_evaluation(; seed=0x5eed)

Run the six-observation daily Medlyn evaluation with measured stomatal
conductance forced and uncertainty propagated with 2,000 particles.
"""
function run_daily_evaluation(; seed=0x5eed)
    Random.seed!(seed)

    fixture = normpath(
        joinpath(@__DIR__, "..", "inputs", "evaluation", "medlyn_daily.csv"),
    )
    observations = CSV.read(fixture, DataFrame;
        types=Dict(:time => Time),
        dateformat=Dict(:time => dateformat"HH:MM"),
    )

    # Fitted on the 29 main-branch A-Ci observations for leaf age 1 on
    # 2001-11-14. Freezing the fit keeps this a simulation-quality regression.
    fitted = (
        VcMaxRef=76.92258957980812,
        JMaxRef=144.11325631779883,
        RdRef=0.0,
        TPURef=10.824455548761254,
    )
    constants = Constants()

    rows = MonteCarloMeasurements.@unsafe map(eachrow(observations)) do row
        environment = Atmosphere(
            T=row.T ± 0.1,
            Wind=40.0 ± 10.0,
            P=row.P ± (0.001 * row.P),
            Rh=(row.RH_percent / 100) ± 0.01,
            Cₐ=row.Ca ± 10.0,
            duration=Minute(1),
        )
        absorbed_ppfd = row.PPFD * 0.85
        measured_Gs = gsw_to_gsc(row.Gsw)
        scene = CompositeModel(
            Monteith(maxiter=100),
            Fvcb(; fitted...),
            PaperForcedGs();
            status=Status(
                Ra_SW_f=(absorbed_ppfd ± (0.1 * absorbed_ppfd)) / 4.57,
                sky_fraction=1.0,
                aPPFD=absorbed_ppfd ± (0.1 * absorbed_ppfd),
                d=MonteCarloMeasurements.:..(0.01, 0.10),
                Gₛ=measured_Gs ± 0.0,
            ),
            environment=environment,
            type_promotion=Dict(Float64 => Particles{Float64,2000}),
        )
        run!(scene; constants=constants)
        status = evaluation_leaf_status(scene)

        return (
            Dl=status.Dₗ,
            Tl=status.Tₗ,
            A=status.A,
            E=status.λE / (environment.λ * constants.Mₕ₂ₒ) * 1000,
        )
    end

    return (
        time=Dates.format.(observations.time, dateformat"HH:MM"),
        observed=(
            Dl=collect(observations.Dl),
            Tl=collect(observations.Tl),
            A=collect(observations.A),
            E=collect(observations.E),
        ),
        simulated=(
            Dl=getproperty.(rows, :Dl),
            Tl=getproperty.(rows, :Tl),
            A=getproperty.(rows, :A),
            E=getproperty.(rows, :E),
        ),
        metadata=(n_observations=nrow(observations), seed=seed),
    )
end

"""
    run_schymanski_evaluation()

Simulate the artificial leaf from Schymanski and Or (2017), figure 6a.
Keep the measured net radiation and the authors' numerical solution separate
from the prescribed shortwave flux.
"""
function run_schymanski_evaluation()
    data_dir = normpath(
        joinpath(@__DIR__, "..", "..", "docs", "src", "data", "schymanski_et_al_2017"),
    )
    observations = CSV.read(joinpath(data_dir, "results1_6a.csv"), DataFrame)
    parameters = read_evaluation_parameters(joinpath(data_dir, "vdict_6a.txt"))
    sort!(observations, :v_w)

    constants = Constants(
        Cₚ=parameters["c_pa"],
        ε=parameters["epsilon"],
        λ₀=parameters["lambda_E"],
        R=parameters["R_mol"],
        σ=parameters["sigm"],
        Mₕ₂ₒ=parameters["M_w"],
    )

    model = Monteith(
        aₛₕ=Int(parameters["a_sh"]),
        aₛᵥ=Int(parameters["a_s"]),
        ε=parameters["epsilon_l"],
        maxiter=20,
    )
    rows = map(eachrow(observations)) do row
        temperature = row.T_a - parameters["T0"]
        pressure = row.P_a / 1000
        environment = Atmosphere(
            T=temperature,
            Wind=row.v_w,
            P=pressure,
            Rh=rh_from_e(row.P_wa / 1000, temperature),
            # Eq. 2, both faces see an ideal enclosure. Monteith approximates
            # wall temperature by air temperature. Constants.ε is a mass ratio.
            ε=1.0,
            duration=Minute(1),
        )
        # Figure 6a prescribes g_sw for the perforated foil, in m/s.
        water = ms_to_mol(row.g_sw, temperature, pressure, constants.R, constants.K₀)
        scene = CompositeModel(
            model,
            ConstantA(0.0);
            status=Status(
                Ra_SW_f=row.R_s,
                sky_fraction=2.0,
                d=row.L_l,
                Gₛ=gsw_to_gsc(water, constants.Gsc_to_Gsw),
                Gₗw=water,
            ),
            environment=environment,
        )
        run!(scene; constants=constants)
        status = evaluation_leaf_status(scene)
        return (H=status.H, LE=status.λE, Rn=status.Rn, Tl=status.Tₗ, iter=status.iter)
    end

    return (
        wind=collect(observations.v_w),
        forcing=(shortwave=observations.R_s, air_K=observations.T_a, gsw_ms=observations.g_sw),
        observed=(
            H=collect(observations.Hlmeas),
            LE=collect(observations.Elmeas),
            Rn=collect(observations.Rn_leaf),
            Tl=observations.Tlmeas .- parameters["T0"],
        ),
        # The authors count net longwave loss as positive (Eq. 1).
        reference=(Rn=observations.R_s .- observations.R_ll, wall_K=observations.T_w),
        simulated=(
            H=getproperty.(rows, :H),
            LE=getproperty.(rows, :LE),
            Rn=getproperty.(rows, :Rn),
            Tl=getproperty.(rows, :Tl),
            iter=getproperty.(rows, :iter),
        ),
        metadata=(n_observations=nrow(observations), maxiter=model.maxiter),
    )
end
