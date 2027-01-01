module WetPaper

using PlantBiophysics, PlantSimEngine, PlantMeteo, CSV, Dates, Statistics
import Downloads, SHA

const source = "https://raw.githubusercontent.com/schymans/Schymanski_experimental_2016/d70cebea2f42e1583fd790b9d5bf3671159e66be/data/"
const experiments = (
    ("8a", "exp_maxgs1.csv", "b005443039b63acbb938ae180273e7e993c2f23fb50803239aa2472c9dea7398", 9:14),
    ("8b", "exp_maxgs_black_Tdew.csv", "f88437a6f66fdb45d42455edaee356f8eff221aff0341da8b438b4713bccc0db", 1:9),
    ("9a", "exp_maxgs_Rs400_vw.csv", "0149f668197dbb8b07eb6e8cabff62db79dbbf17b6ab751a074f3893e209bdb8", 1:12))
const P, T0, R, Mw, Lv, side = 101325., 273.15, 8.314472, 0.018, 2.45e6, 0.03

function prediction(r, sw)
    Ta = r.T_chamber + T0
    Td = T0 + 1.06*r.T_dew - 2.45
    inlet_pressure = 611 * exp(Lv*Mw/R * (1/273 - 1/Td))
    dry = r.Air_inflow / 60_000 * P / (R*T0)
    inlet = dry * inlet_pressure / (P - inlet_pressure)
    # Chamber transport coefficients. Use the stated piecewise Nusselt
    # relation with min(Re, 3000) for the laminar contribution.
    Re = r.Wind * side / (9e-8*Ta - 1.13e-5)
    transition = min(Re, 3000.)
    Nu = (0.037*(Re^0.8 - transition^0.8) + 0.664*sqrt(transition)) * cbrt(0.71)
    hc = Nu * (6.84e-5*Ta + 0.00563) / side
    # One wet face, two heat exchanging faces. All model fluxes are
    # per total exposed area, while the published flux is per wet face.
    ratio = 0.5 * ((1.49e-7*Ta - 1.96e-5)/(1.32e-7*Ta - 1.73e-5))^(2/3)
    c = Constants(Cₚ=1010., σ=5.67e-8, R=R, Mₕ₂ₒ=Mw, Gbₕ_to_Gbₕ₂ₒ=ratio)
    m = SurfaceEnergy(water_capacity=0.1, initial_water=0.1, ε=1.)
    # Each humidity trial starts with a fresh film. Chamber air gains the
    # *predicted* flux. Neither measured water flow nor surface T is an input.
    function trial(e)
        ρ = ((P-e)*0.02884 + Mw*e) / (R*Ta)
        air = (T=r.T_chamber, e=e/1000, ρ=ρ, λ=Lv, duration=Minute(1))
        s = Status(; PlantSimEngine.outputs_(m)..., Ra_SW_f=sw/2,
            Ri_LW_f=c.σ*Ta^4, Gbₕ=hc/(ρ*c.Cₚ), water_input=0.)
        run!(m, s, air, c, nothing)
        outlet = inlet + 2 * side^2 * s.evaporation / (60*Mw)
        return e - P * outlet / (dry + outlet), s
    end
    lo, hi = inlet_pressure, 1000*e_sat(r.T_chamber)
    @assert first(trial(lo)) <= 0 <= first(trial(hi))
    for _ in 1:46
        e = (lo + hi) / 2
        residual, s = trial(e)
        if abs(residual) < 1e-7
            @assert s.surface_water > 0
            return s.organ_temperature_C, 2*s.λE
        end
        residual > 0 ? (hi = e) : (lo = e)
    end
    error("Unresolved chamber water balance")
end

function observations(dir)
    results = NamedTuple[]
    for (arm, name, sha, selected) in experiments
        file = joinpath(dir, name)
        isfile(file) || Downloads.download(source * name, file)
        bytes2hex(SHA.sha256(read(file))) == sha || error("Unexpected input file: $name")
        data = CSV.File(file; delim=';', skipto=3, ntasks=1)
        for i in selected
            r = data[i]
            count(==(r.lc_time), data.lc_time) == 1 || continue
            sw = arm == "9a" ? abs(r.Rn_above_leaf) : 0.
            T, LE = prediction(r, sw)
            LEobs = -r.water_flow_avg * 1e-6 * Lv / (60*side^2)
            push!(results, (; arm, row=i, T, Tobs=r.T_leaf_in, IR=r.T_leaf_IR, LE, LEobs))
        end
    end
    return results
end

function errors(x)
    (; bias=mean(x), mae=mean(abs,x), rmse=sqrt(mean(abs2,x)))
end

function evaluate(dir)
    rows = observations(dir)
    @assert length(rows) == 25
    @assert isapprox(rows[1].T,17.13659213; atol=1e-6)
    @assert isapprox(rows[1].LE,267.29478686; atol=1e-5)
    for group in (("8a",), ("8b",), ("8a","8b"), ("9a",))
        arm = filter(r -> r.arm in group, rows)
        println((group=group, n=length(arm), temperature=errors([r.T-r.Tobs for r in arm]),
            infrared=errors([r.T-r.IR for r in arm]),
            latent=errors([r.LE-r.LEobs for r in arm])))
    end
    return rows
end

end
