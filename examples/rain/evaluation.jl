module RainEvaluation
using PlantBiophysics, PlantSimEngine, PlantMeteo, CSV, Dates, Statistics

const fixtures = joinpath(@__DIR__, "..", "..", "test", "inputs", "evaluation")
errors(x) = (; bias=mean(x), mae=mean(abs,x), rmse=sqrt(mean(abs2,x)))

# Compare one equilibrium temperature for the whole fruit with local
# infrared readings. The sun and shade cases are sensitivity scenarios.
function apple(r, Ta, exposure)
    d = r.diameter_mm / 1000
    ν, Dh = 1.51e-5, 2.11e-5
    Re, Pr = d*r.wind_ms/ν, ν/Dh
    # Forced convection on a sphere. Eqs. 5–6b of doi:10.1007/s10341-021-00544-y
    laminar = 0.664 * sqrt(Re) * cbrt(Pr)
    turbulent = iszero(Re) ? 0. : 0.037 * Re^0.8 * Pr / (1 + 2.443 * Re^(-0.1) * (Pr^(2/3)-1))
    gb = (2 + hypot(laminar, turbulent)) * Dh / d
    air = Atmosphere(T=Ta, Rh=r.RH_pct/100, Wind=r.wind_ms, duration=Hour(1))
    apple = SurfaceEnergy(water_capacity=0., ε=0.95)
    s = Status(; PlantSimEngine.outputs_(apple)...,
        Ra_SW_f=exposure * (1-0.55) * r.SW_global_Wm2 / 4,
        Ri_LW_f=black_body(Ta), Gbₕ=gb, water_input=0.)
    run!(apple, s, air, Constants(), nothing)
    return s.organ_temperature_C
end

function orchard()
    records = CSV.File(joinpath(fixtures, "apple_seasonal.csv"))
    rows = [(date=r.date, tree=r.tree, apple=r.apple, Tobs=r.T_fruit_C,
        air=r.T_air_C, shade=apple(r,r.T_air_C,0.), sun=apple(r,r.T_air_C,1.),
        station=r.station_C, sun_station=apple(r,r.station_C,1.)) for r in records]
    @assert length(rows) == 144
    @assert all(r -> isapprox(r.air,r.shade; atol=1e-8), rows)
    @assert all(r -> r.rain_mm == r.wetness_min == 0, records)
    for date in (unique(r.date for r in rows)..., nothing)
        subset = filter(r -> isnothing(date) || r.date==date, rows)
        err(k) = errors([getproperty(r,k)-r.Tobs for r in subset])
        println((; date, n=length(subset), measured=mean(r.Tobs for r in subset),
            air=err(:air), sun=err(:sun), station=err(:station), sun_station=err(:sun_station)))
    end
    return rows
end

# Li and Tian (2025) report the projected cover and leaf and stem area
# indices, without individual meshes. Use a single effective canopy on 1 m².
const area = 2.23 + 0.154
const rain = RainInterception(plot_area=1., rain_area=Dict(:crown=>0.70),
    surface_area=Dict(:crown=>area))

function experiment(intensity, cap, gb)
    air = Atmosphere(T=14., Rh=0.8, Wind=0., duration=Second(30),
        Precipitations=intensity/120)
    scene = CompositeModel(
        Object(:plot; scale=:Scene),
        Object(:crown; parent=:plot, scale=:Crown,
            status=Status(Ra_SW_f=0., Ri_LW_f=black_body(14.), Gbₕ=gb));
        applications=(
            ModelSpec(rain; on=One(scale=:Scene),
                outputs_to=(OutputTo(Many(scale=:Crown, within=SceneScope()); coverage=:exact),)),
            ModelSpec(SurfaceEnergy(water_capacity=cap); on=One(scale=:Crown)),
        ), environment=Weather(fill(air,30)))
    rows = collect_outputs(run!(scene; steps=30,outputs=:all); sink=nothing)
    values_for(key) = [r.value for r in rows if r.variable == key]
    # Compare rainfall minus all water reaching the ground. Runoff leaves
    # the scene immediately. The zero-time sample is the dry initial state.
    retained = cumsum(values_for(:intercepted_rain) .- area .* values_for(:runoff))
    mass = area .* (values_for(:surface_water) .+ cumsum(values_for(:evaporation)))
    @assert isapprox(retained,mass; atol=1e-10)
    @assert all(isapprox.(values_for(:direct_throughfall), 0.3*intensity/120))
    return [0.; retained]
end

function rainfall(; gb=0.01)
    records = CSV.File(joinpath(fixtures, "li_interception.csv"))
    @assert length(records) == 155
    reference = only(r.interception_mm for r in records if r.rain_mm_h==40 && r.time_s==900)
    # Estimate one capacity from one endpoint. No other observations
    # enter the model. Re-estimate when testing another air conductance.
    lo, hi = 0., 1.
    for _ in 1:32
        cap = (lo + hi)/2
        if last(experiment(40,cap,gb)) > reference
            hi = cap
        else
            lo = cap
        end
    end
    cap = (lo + hi)/2
    rows = NamedTuple[]
    for intensity in (10,20,40,80,120)
        measured = filter(r -> r.rain_mm_h == intensity, collect(records))
        @assert [r.time_s for r in measured] == collect(0:30:900)
        simulated = experiment(intensity,cap,gb)
        observed = [r.interception_mm for r in measured]
        intensity == 40 && @assert isapprox(last(simulated),reference; atol=1e-8)
        println((; intensity, cap, gb, observed=last(observed), model=last(simulated),
            series=errors((simulated-observed)[2:end])))
        for (i,r) in enumerate(measured)
            push!(rows,(; intensity, time_s=r.time_s, measured=observed[i],
                predicted=simulated[i], calibration_event=intensity==40))
        end
    end
    held = [r.predicted-r.measured for r in rows if !r.calibration_event && r.time_s > 0]
    println((; n=length(held), held=errors(held)))
    return rows
end

end
