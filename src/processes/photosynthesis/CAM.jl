@process "cam_carbon_balance" """
Carbon exchange and vacuolar storage in a leaf with crassulacean acid
metabolism (CAM). Advance the store once per physical interval.
""" verbose=false

"""
    CAMCarbonBalance(; capacity, initial=zero(capacity))

Track the CO₂ stored as malate per unit leaf area. `capacity`, `initial` and
the end-of-step stock `malate` are in µmol releasable CO₂ m⁻². Each leaf
keeps its own stock. Schedule this process outside iterative energy solves.

Supply four rates in µmol CO₂ m⁻² s⁻¹ for each interval.

- `cam_fixation` and `cam_release` are potential gross fluxes into and
  out of the store, respectively. Released CO₂ is assumed to be refixed.
- `R_dv` is respiration supplying the storage pathway. The net atmospheric
  flux through that pathway, `A_sv`, can be negative when fixation is small.
- `A_sc` is direct net uptake by the Calvin cycle, excluding release from
  the store and the respiration already accounted for by `R_dv`.

The outputs `A` (net uptake from air), `A_sv`, `A_vc` (realised release)
and `carbon_gain` (net gain outside the store) are mean rates over
`environment.duration`. Only `A` enters the atmospheric carbon budget.

The balances follow [Hartzell et al. (2018), Eqs. 6–7](https://arxiv.org/pdf/1804.10667#page=10).
Here the caller supplies the flux drivers and their timing. The finite
capacity and piecewise-constant rates replace the Photo3 oscillator and
kinetic equations. This is a carbon budget with prescribed physiology.
"""
struct CAMCarbonBalance{T} <: AbstractCam_Carbon_BalanceModel
    capacity::T
    initial::T
    function CAMCarbonBalance(; capacity, initial=zero(capacity))
        limit, stock = promote(float(capacity), float(initial))
        isfinite(limit) && limit > 0 && 0 <= stock <= limit ||
            throw(ArgumentError("CAM requires finite capacity > 0 and 0 ≤ initial ≤ capacity"))
        new{typeof(limit)}(limit, stock)
    end
end

Base.eltype(::CAMCarbonBalance{T}) where {T} = T
PlantSimEngine.inputs_(::CAMCarbonBalance) = (
    cam_fixation=PlantSimEngine.Required(Real), cam_release=PlantSimEngine.Required(Real),
    A_sc=PlantSimEngine.Required(Real), R_dv=PlantSimEngine.Required(Real),
)
PlantSimEngine.environment_inputs_(::CAMCarbonBalance) = (duration=Dates.Second(1),)
PlantSimEngine.outputs_(m::CAMCarbonBalance) = (
    malate=m.initial, A=zero(m.initial), A_sv=zero(m.initial),
    A_vc=zero(m.initial), carbon_gain=zero(m.initial),
)
function PlantSimEngine.variable_contracts_(::CAMCarbonBalance)
    rate = PlantSimEngine.VariableContract(unit=:micromol_co2, basis=:surface_area,
        temporal=:second, aggregation=:rate, extent=:intensive)
    stock = PlantSimEngine.VariableContract(unit=:micromol_co2, basis=:surface_area,
        temporal=:instantaneous, aggregation=:state, extent=:intensive)
    return (cam_fixation=rate, cam_release=rate, A_sc=rate, R_dv=rate,
        malate=stock, A=rate, A_sv=rate, A_vc=rate, carbon_gain=rate)
end

# Preserve rates at a coarser clock and hold the final stock.
PlantSimEngine.output_policy(::Type{<:CAMCarbonBalance}) = (
    malate=PlantSimEngine.Aggregate(PlantMeteo.LastReducer()),
    A=PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted()),
    A_sv=PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted()),
    A_vc=PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted()),
    carbon_gain=PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted()),
)
PlantSimEngine.Authoring.model_metadata(::CAMCarbonBalance) = (
    hypothesis="CO₂ stored as malate exchanges with the atmosphere and the Calvin cycle at prescribed potential rates.",
    reference="Hartzell et al. (2018), Photo3 carbon balances. https://doi.org/10.1016/j.ecolmodel.2018.06.012",
    maturity=:prescribed_flux_balance,
    validation="Carbon conservation and bounded storage tests. Species responses require independent forcing and evaluation.",
)
PlantSimEngine.Authoring.parameter_metadata(::CAMCarbonBalance) = (
    capacity=(description="Maximum releasable CO₂ stored as malate per leaf area.",
        unit=:micromol_co2_per_m2, domain=(minimum=0,)),
    initial=(description="Stored CO₂ per leaf area before the first interval.",
        unit=:micromol_co2_per_m2, domain=(minimum=0,)),
)

function _check_cam_state(capacity, s)
    all(isfinite, (s.malate, s.cam_fixation, s.cam_release, s.A_sc, s.R_dv)) &&
        s.malate >= 0 && _within_capacity(s.malate, capacity) &&
        s.cam_fixation >= 0 && s.cam_release >= 0 && s.R_dv >= 0 ||
        throw(ArgumentError("CAM requires a bounded stock and finite rates. Only A_sc may be negative."))
    return nothing
end

function _cam_seconds(m, status, environment, context)
    _check_cam_state(m.capacity, status)
    hasproperty(environment, :duration) ||
        throw(ArgumentError("CAMCarbonBalance requires an environment duration"))
    dt = oftype(m.capacity, PlantMeteo.positive_duration_seconds(environment.duration))
    isfinite(dt) && dt > 0 || throw(ArgumentError("CAM interval outside representable range"))
    return dt
end

function _check_cam_fluxes(uptake, gain, context)
    all(isfinite, (uptake, gain)) || throw(DomainError((uptake, gain), "CAM flux overflow"))
    return nothing
end

function PlantSimEngine.run!(m::CAMCarbonBalance, status, environment,
    constants=PlantMeteo.Constants(), context=nothing)
    dt = _cam_seconds(m, status, environment, context)
    # A store filled on the device can be exactly Float32(capacity), slightly
    # above the limit when a higher-precision CPU resumes the simulation.
    stock = min(status.malate, m.capacity)
    fixation, release = status.cam_fixation, status.cam_release
    direct, respiration = status.A_sc, status.R_dv

    # Limit only the excess flux. When both pathways operate, the smaller
    # flux continues even if the vacuole fills or empties during the interval.
    change = (fixation - release) * dt
    if change >= m.capacity - stock
        fixation = release + (m.capacity - stock) / dt
        next_stock = m.capacity
    elseif change <= -stock
        release = fixation + stock / dt
        next_stock = zero(stock)
    else
        next_stock = stock + change
    end

    # S = L_M M in Photo3. A_sv + R_dv is gross fixation, so A_vc
    # appears in the non-store balance but never in atmospheric uptake.
    via_store = fixation - respiration
    uptake = direct + via_store
    gain = direct + release - respiration
    _check_cam_fluxes(uptake, gain, context)
    status.A_sv = via_store
    status.A_vc = release
    status.A = uptake
    status.carbon_gain = gain
    status.malate = next_stock
    return nothing
end
