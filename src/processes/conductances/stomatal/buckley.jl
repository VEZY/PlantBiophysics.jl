"""
    Buckley(; Emax_mmol, p_nmol, b0)

Steady stomatal conductance from prescribed net assimilation `A`, the net
assimilation at saturating CO₂ under the same conditions `Aₘ` (both in
µmol CO₂ m⁻² s⁻¹), leaf-to-air vapour pressure difference `Dₗ` and atmospheric
pressure `P` (both in kPa). Applies Eqs. 3b and 5 in
[Buckley, Lamour et al. (2026)](https://doi.org/10.1111/gcb.70999).

- `Emax_mmol` is the maximum transpiration rate in mmol H₂O m⁻² s⁻¹.
- `p_nmol` is the hydraulic conductance divided by stomatal sensitivity in
  nmol m⁻² s⁻¹ (Table 1).
- `b0` is the basal opening potential in µmol CO₂ m⁻² s⁻¹.

Outputs `Gₗw` (water vapour) and `Gₛ` (CO₂) are stomatal conductances in
mol m⁻² s⁻¹. This formulation excludes condensation and cuticular exchange.
It requires a supplied carbon state. The analytical [`Fvcb`](@ref) coupling
assumes an affine stomatal law and cannot solve this nonlinear response.
"""
struct Buckley{T} <: AbstractStomatal_ConductanceModel
    Emax_mmol::T
    p_nmol::T
    b0::T
    function Buckley(; Emax_mmol, p_nmol, b0)
        e, p, basal = promote(float(Emax_mmol), float(p_nmol), float(b0))
        all(isfinite, (e, p, basal)) && e >= 0 && p > 0 && basal >= 0 ||
            throw(ArgumentError("Require finite Emax_mmol ≥ 0, p_nmol > 0 and b0 ≥ 0"))
        new{typeof(e)}(e, p, basal)
    end
end

Base.eltype(::Buckley{T}) where {T} = T
PlantSimEngine.inputs_(::Buckley) = (
    A=PlantSimEngine.Required(Real), Aₘ=PlantSimEngine.Required(Real),
    Dₗ=PlantSimEngine.Required(Real),
)
PlantSimEngine.environment_inputs_(::Buckley) = (P=101.3,)
PlantSimEngine.outputs_(m::Buckley) = (Gₛ=zero(m.b0), Gₗw=zero(m.b0))
function PlantSimEngine.variable_contracts_(::Buckley)
    carbon = PlantSimEngine.VariableContract(unit=:micromol_co2, basis=:surface_area,
        temporal=:second, aggregation=:rate, extent=:intensive)
    pressure = PlantSimEngine.VariableContract(unit=:kilopascal, basis=nothing,
        temporal=:instantaneous, aggregation=:state, extent=:intensive)
    return (A=carbon, Aₘ=carbon, Dₗ=pressure, P=pressure,
        Gₛ=STOMATAL_CO2_CONDUCTANCE_CONTRACT, Gₗw=LEAF_WATER_CONDUCTANCE_CONTRACT)
end
PlantSimEngine.output_policy(::Type{<:Buckley}) = (
    Gₛ=PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted()),
    Gₗw=PlantSimEngine.Aggregate(PlantMeteo.MeanWeighted()),
)
PlantSimEngine.Authoring.model_metadata(::Buckley) = (
    hypothesis="Stomatal opening depends on residual photosynthetic capacity and hydraulic supply.",
    reference="Buckley, Lamour et al. (2026), Eqs. 3b and 5. https://doi.org/10.1111/gcb.70999",
    maturity=:steady_state,
    validation="Conditional conductance compared with the authors' gasxNEW calculation at supplied assimilation.",
)

gs_coupling(::Buckley, status, environment, constants=nothing, context=nothing) =
    throw(ArgumentError("Buckley requires supplied A and Aₘ. The affine stomatal solver cannot represent Eq. 5."))

function _buckley_failure(status, context, gsw)
    isnothing(gsw) && throw(ArgumentError("Buckley requires finite A ≤ Aₘ and 0 ≤ Dₗ < P"))
    throw(DomainError(gsw, "Nonfinite stomatal water conductance"))
end

function PlantSimEngine.run!(m::Buckley, status, environment,
    constants=PlantMeteo.Constants(), context=nothing)
    A, Am, D, P = status.A, status.Aₘ, status.Dₗ, environment.P
    all(isfinite, (A, Am, D, P)) && Am >= A && 0 <= D < P ||
        return _buckley_failure(status, context, nothing)
    b = (Am - A) + m.b0
    # Δw in mmol/mol makes b*Δw numerically comparable to p in nmol m⁻² s⁻¹.
    Δw = 1000 * (D / P)
    gsw = m.Emax_mmol * b / (m.p_nmol + b * Δw)
    isfinite(gsw) || return _buckley_failure(status, context, gsw)
    status.Gₛ = gsw_to_gsc(gsw, constants.Gsc_to_Gsw)
    status.Gₗw = gsw
    return nothing
end
