"""
    C4Raw(; VcMaxRef=40, VpMaxRef=200, Vpr=80, JMaxOpt=400,
          RdRef=VcMaxRef/100, gbs=0.003, fcyc=0.3, O₂=210, gmRef=Inf)

Steady-state C₄ net assimilation at prescribed intercellular CO₂ `Cᵢ`
(µmol mol⁻¹), leaf temperature `Tₗ` (°C), absorbed `aPPFD` (µmol photons
m⁻² s⁻¹) and atmospheric pressure `P` (kPa). Outputs `A` in µmol CO₂ m⁻² s⁻¹.

The defaults illustrate Table 1 of [von Caemmerer (2021)](https://doi.org/10.1093/jxb/erab266).
`VcMaxRef`, `VpMaxRef` and `RdRef` are Rubisco capacity, PEP carboxylase
capacity and respiration at 25 °C. `Vpr` is the PEP regeneration ceiling.
These rates are in µmol m⁻² s⁻¹. `JMaxOpt` is maximum linear electron
transport **at 43 °C** (µmol electrons m⁻² s⁻¹). `gbs` is bundle sheath
conductance (mol m⁻² s⁻¹ bar⁻¹), `fcyc` the cyclic electron fraction
and `O₂` the oxygen mole fraction (mmol mol⁻¹).

`gmRef` is mesophyll conductance at 25 °C (mol m⁻² s⁻¹ bar⁻¹). Its default
`Inf` neglects mesophyll resistance. Use `gmRef=1.0` for the value in Table 1.
The model assumes zero bundle sheath O₂ evolution. Like [`FvcbRaw`](@ref),
it requires a supplied `Cᵢ` and has no stomatal dependency.
"""
struct C4Raw{T} <: AbstractPhotosynthesisModel
    VcMaxRef::T
    VpMaxRef::T
    Vpr::T
    JMaxOpt::T
    RdRef::T
    gbs::T
    fcyc::T
    O₂::T
    gmRef::T

    function C4Raw(; VcMaxRef=40.0, VpMaxRef=200, Vpr=80, JMaxOpt=400,
        RdRef=VcMaxRef / 100, gbs=oftype(float(VcMaxRef), 0.003),
        fcyc=oftype(float(VcMaxRef), 0.3), O₂=210, gmRef=oftype(float(VcMaxRef), Inf))
        values = promote(float(VcMaxRef), VpMaxRef, Vpr, JMaxOpt, RdRef, gbs, fcyc, O₂)
        all(isfinite, values) && VcMaxRef > 0 && VpMaxRef > 0 && Vpr > 0 &&
            JMaxOpt > 0 && RdRef >= 0 && gbs > 0 && 0 <= fcyc < 1 && 0 < O₂ < 1000 ||
            throw(ArgumentError("C4Raw requires finite positive capacities and gbs, RdRef ≥ 0, 0 ≤ fcyc < 1 and 0 < O₂ < 1000"))
        gmRef > 0 || throw(ArgumentError("C4Raw requires gmRef > 0 or Inf"))
        parameters = promote(values..., gmRef)
        new{typeof(first(parameters))}(parameters...)
    end
end

Base.eltype(::C4Raw{T}) where {T} = T
PlantSimEngine.inputs_(::C4Raw) = (
    aPPFD=PlantSimEngine.Required(Real), Tₗ=PlantSimEngine.Required(Real),
    Cᵢ=PlantSimEngine.Required(Real))
PlantSimEngine.environment_inputs_(::C4Raw) = (P=101.3,)
PlantSimEngine.outputs_(::C4Raw) = (A=-Inf,)
PlantSimEngine.variable_contracts_(::C4Raw) = (
    aPPFD=LEAF_PAR_PHOTON_FLUX_CONTRACT,
    Tₗ=PlantSimEngine.VariableContract(unit=:degree_celsius, basis=:object,
        temporal=:instantaneous, aggregation=:state, extent=:intensive),
    Cᵢ=PlantSimEngine.VariableContract(unit=:micromol_co2_per_mol, basis=:object,
        temporal=:instantaneous, aggregation=:state, extent=:intensive),
    A=PlantSimEngine.VariableContract(unit=:micromol_co2, basis=:surface_area,
        temporal=:second, aggregation=:rate, extent=:intensive))
PlantSimEngine.timestep_hint(::Type{<:C4Raw}) = (
    required=(Dates.Minute(1), Dates.Hour(6)), preferred=Dates.Hour(1))
PlantSimEngine.output_policy(::Type{<:C4Raw}) = (
    A=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),)
PlantSimEngine.Authoring.model_metadata(::C4Raw) = (
    hypothesis="Steady C₄ exchange with optional mesophyll resistance and no bundle sheath O₂ evolution.",
    reference="von Caemmerer (2021), Table 1 and Eqs. 10, 12, 19, 31, 34–37, 45, 50. https://doi.org/10.1093/jxb/erab266",
    maturity=:steady_state,
    validation="Numerical balances and two high-light PhotoGEA curves without species-specific fitting.")

# Eliminate bundle sheath CO₂ Cbs between the two balances, Eqs. 10, 12
# or 36, 37 of von Caemmerer (2021). For u = A + Rd and B = Vp + gbs*Cm
# + Rd - Rm, u = V*(Cbs - Γ)/(Cbs + K) and gbs*Cbs = B - u.
# Only the smaller root has Cbs ≥ 0. Rationalize it near compensation.
function _c4_rate(B, V, K, Γ, gbs, Rd)
    supply = B + gbs * K
    discriminant = (supply - V)^2 + 4 * V * gbs * (K + Γ)
    return 2 * V * (B - gbs * Γ) / (supply + V + sqrt(discriminant)) - Rd
end

# Keep the diagnostics on the host. An invalid trial on a device returns
# nothing to the caller, which must invalidate the entire gas-exchange state.
_c4_error(error, context) = throw(error())

function _c4_kinetics(m, light, T, P, constants, context)
    isfinite(light) && light >= 0 &&
        isfinite(T) && T > constants.K₀ && isfinite(P) && P > 0 ||
        return _c4_error(() -> ArgumentError("C₄ requires finite aPPFD ≥ 0, Tₗ above absolute zero and P > 0"), context)

    # Table 1. Pressure in bar converts µmol/mol to µbar and mmol/mol to mbar.
    bar = P / 100
    Os = m.O₂ * bar
    Tk, Tr, R = T - constants.K₀, 25 - constants.K₀, constants.R
    Rd = arrhenius(m.RdRef, 66_400, Tk, Tr, R)
    Γ = arrhenius(_literal(Tk, 0.0003817), 31_100, Tk, Tr, R) * (1000 * Os)
    Kc = arrhenius(1210, 64_200, Tk, Tr, R)
    Ko = arrhenius(292, 10_500, Tk, Tr, R)
    Kp = arrhenius(82, 38_300, Tk, Tr, R)
    Vcmax = arrhenius(m.VcMaxRef, 78_000, Tk, Tr, R)
    Vpmax = arrhenius(m.VpMaxRef, 50_100, Tk, Tr, R)
    # Eq. 50. Convert conductance per bar to a mole-fraction basis for diffusion.
    Gm = isinf(m.gmRef) ? m.gmRef : arrhenius(m.gmRef, 49_800, Tk, Tr, R) * bar
    isinf(m.gmRef) || (isfinite(Gm) && Gm > 0) ||
        return _c4_error(() -> DomainError(Gm, "Invalid mesophyll conductance"), context)
    # Eqs. 31, 34–37. Absorptance is already included in aPPFD.
    Jmax = m.JMaxOpt * exp(-((T - 43) / 26)^2)
    ρ = (1 - m.fcyc) / (2 - m.fcyc)
    J = get_J(light, Jmax, ρ * _literal(ρ, 0.85), _literal(ρ, 0.7))
    JATP = J * (3 - m.fcyc) / (4 * (1 - m.fcyc))
    # At x=0.4 both x/2 and (1-x)/3 equal 1/5.
    return (; bar, Gm, Rd, Γ, Kp, Vcmax, Vpmax, Km=Kc * (1 + Os / Ko), Vj=JATP / 5)
end

# Trial mesophyll mole fraction in µmol/mol, converted here to µbar.
function _c4_exchange(m, Cm_ppm, b)
    iszero(b.Vj) && return (A=-b.Rd, Vp=zero(b.Rd))
    Cm = Cm_ppm * b.bar
    Vp = min(b.Vpmax * Cm / (Cm + b.Kp), m.Vpr) # Eq. 19
    offset = m.gbs * Cm + b.Rd / 2 # Rm = Rd/2
    Ac = _c4_rate(Vp + offset, b.Vcmax, b.Km, b.Γ, m.gbs, b.Rd)
    Aj = _c4_rate(b.Vj + offset, b.Vj, 7 * b.Γ / 3, b.Γ, m.gbs, b.Rd)
    # Keep the PEP rate from the same limitation as assimilation (Eq. 45).
    return Ac <= Aj ? (A=Ac, Vp=Vp) : (A=Aj, Vp=b.Vj)
end

function PlantSimEngine.run!(m::C4Raw, status, environment,
    constants=PlantMeteo.Constants(), context=nothing)
    isfinite(status.Cᵢ) && status.Cᵢ >= 0 ||
        return _c4_error(() -> ArgumentError("C4Raw requires finite Cᵢ ≥ 0"), context)
    b = _c4_kinetics(m, status.aPPFD, status.Tₗ, environment.P, constants, context)
    isnothing(b) && return nothing
    Cm = _c4_mesophyll(m, b, status.Cᵢ, context)
    isnothing(Cm) && return nothing
    s = _c4_exchange(m, Cm, b)
    isfinite(s.A) || return _c4_error(() -> DomainError(s.A, "Nonfinite C₄ assimilation"), context)
    status.A = s.A
    return nothing
end

"""
    C4(; kwargs...)
    C4(base::C4Raw)

Couple [`C4Raw`](@ref) to an interchangeable affine stomatal model with
nonnegative intercept and slope. Supply `Cₛ` (leaf-surface CO₂ in µmol mol⁻¹)
instead of `Cᵢ`, and the inputs of the chosen stomatal model. The keyword
parameters are those of [`C4Raw`](@ref).

Returns net uptake `A`, intercellular `Cᵢ` and bundle sheath `C꜀` (both
µmol mol⁻¹), stomatal CO₂ conductance `Gₛ` and leaf water conductance `Gₗw`.
Stomata and mesophyll act in series. A nonzero cuticular path is rejected.
"""
struct C4{T} <: AbstractPhotosynthesisModel
    base::C4Raw{T}
end

C4(; kwargs...) = C4(C4Raw(; kwargs...))
Base.eltype(m::C4) = eltype(m.base)
PlantSimEngine.inputs_(::C4) = (
    aPPFD=PlantSimEngine.Required(Real), Tₗ=PlantSimEngine.Required(Real),
    Cₛ=PlantSimEngine.Required(Real))
PlantSimEngine.environment_inputs_(m::C4) = PlantSimEngine.environment_inputs_(m.base)
PlantSimEngine.outputs_(::C4) = (A=-Inf, Cᵢ=-Inf, C꜀=-Inf, Gₛ=-Inf, Gₗw=-Inf)
PlantSimEngine.variable_contracts_(::C4) = COUPLED_LEAF_CONTRACTS
PlantSimEngine.dep(::C4) = (
    stomatal_conductance=PlantSimEngine.Call(
        PlantSimEngine.One(within=PlantSimEngine.Self(), process=:stomatal_conductance)),)
PlantSimEngine.timestep_hint(::Type{C4{T}}) where {T} = PlantSimEngine.timestep_hint(C4Raw{T})
PlantSimEngine.output_policy(::Type{<:C4}) = (
    A=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),
    Cᵢ=PlantSimEngine.Integrate(PlantMeteo.MeanReducer()),
    C꜀=PlantSimEngine.Integrate(PlantMeteo.MeanReducer()),
    Gₛ=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()),
    Gₗw=PlantSimEngine.Integrate(PlantMeteo.DurationSumReducer()))
PlantSimEngine.Authoring.model_metadata(m::C4) = merge(
    PlantSimEngine.Authoring.model_metadata(m.base),
    (hypothesis="Steady C₄ exchange coupled to stomatal CO₂ diffusion, with optional mesophyll resistance and no bundle sheath O₂ evolution.",))

_c4_mesophyll(m, b, Ci, context) = isinf(b.Gm) ? Ci : _c4_bisect(m, b, Ci, _ -> b.Gm, context)

function _c4_solve(m, b, Cs, coupling, context)
    g0, slope, floor_gs = coupling.g0, coupling.slope, coupling.gs_min
    all(isfinite, (g0, slope, floor_gs)) && min(g0, slope, floor_gs) >= 0 ||
        return _c4_error(() -> ArgumentError("C4 needs a finite nonnegative affine stomatal law and floor"), context)
    Cs = first(promote(float(Cs), g0, slope, floor_gs, b.Rd, b.Vj, b.bar))
    # For A > 0 and Gₛ = slope*A the gradient is known exactly. A fully
    # closed leaf would leave Cᵢ undetermined or cannot support its respiration.
    if iszero(g0) && iszero(floor_gs)
        slope > 0 || return _c4_error(() -> DomainError(coupling, "C4 requires a positive conductance"), context)
        Ci = Cs - inv(slope)
        Ci >= 0 || return _c4_error(() -> DomainError(Ci, "C4 requires nonnegative intercellular CO₂"), context)
        Cm = _c4_mesophyll(m, b, Ci, context)
        isnothing(Cm) && return nothing
        _c4_exchange(m, Cm, b).A > 0 ||
            return _c4_error(() -> DomainError(coupling, "C4 has no positive conductance solution"), context)
        return Cm
    end
    # A single solve for the two resistances in series, even with finite Gm.
    function conductance(A)
        gs = max(floor_gs, g0 + slope * A)
        return gs / (1 + gs / b.Gm)
    end
    return _c4_bisect(m, b, Cs, conductance, context)
end

function _c4_bisect(m, b, input, conductance, context)
    source = first(promote(float(input), b.Gm, b.Rd, b.Vj, b.bar))
    if iszero(b.Vj)
        dark_g = conductance(-b.Rd)
        dark_g > 0 || return _c4_error(() -> DomainError(dark_g, "C4 respiration requires a CO₂ pathway"), context)
        return source + b.Rd / dark_g
    end

    # A(Cm) and A / g(A) are nondecreasing. Allow Cm > source in low light.
    lo = zero(source)
    hi = max(source, one(source))
    for _ in 1:64
        A = _c4_exchange(m, hi, b).A
        A >= conductance(A) * (source - hi) && break
        lo, hi = hi, 2 * hi
    end
    for _ in 1:100
        Cm = lo + (hi - lo) / 2
        A = _c4_exchange(m, Cm, b).A
        g = conductance(A)
        residual = A - g * (source - Cm)
        tolerance = 64 * eps(one(residual)) * max(one(A), abs(A), g * source, g * Cm)
        g > 0 && abs(residual) <= tolerance && return Cm
        if residual > 0
            hi = Cm
        else
            lo = Cm
        end
    end
    return _c4_error(() -> DomainError(source, "No converged C4 gas-exchange state"), context)
end

function PlantSimEngine.run!(m::C4, status, environment,
    constants=PlantMeteo.Constants(), context=nothing)
    Cs = status.Cₛ
    isfinite(Cs) && Cs >= 0 ||
        return _c4_error(() -> ArgumentError("C4 requires finite Cₛ ≥ 0"), context)
    stomata = PlantSimEngine.call_model(context, :stomatal_conductance)
    stomata isa CuticularConductance && !iszero(stomata.gcw) &&
        return _c4_error(() -> ArgumentError("C4 does not model cuticular CO₂ diffusion"), context)
    coupling = gs_coupling(stomata, status, environment, constants, context)
    b = _c4_kinetics(m.base, status.aPPFD, status.Tₗ, environment.P, constants, context)
    isnothing(b) && return nothing
    Cm = _c4_solve(m.base, b, Cs, coupling, context)
    isnothing(Cm) && return nothing
    s = _c4_exchange(m.base, Cm, b)
    Ci = Cm + s.A / b.Gm
    Cc = Cm + (s.Vp - s.A - b.Rd / 2) / (m.base.gbs * b.bar) # Eq. 12
    all(isfinite, (s.A, Ci, Cc)) && Ci >= 0 && Cc >= 0 ||
        return _c4_error(() -> DomainError((s.A, Ci, Cc), "Invalid C4 gas-exchange state"), context)
    status.A, status.Cᵢ, status.C꜀ = s.A, Ci, Cc
    PlantSimEngine.run_call!(context, :stomatal_conductance;
        sampled_environment=environment, publish=false)
    gs = max(coupling.gs_min, coupling.g0 + coupling.slope * s.A)
    rtol = 128 * max(eps(one(gs)), eps(one(status.Gₛ)))
    gs > 0 && isfinite(gs) && isapprox(status.Gₛ, gs; rtol, atol=0) ||
        return _c4_error(() -> ErrorException("C4 stomatal execution disagrees with gs_coupling"), context)
    return nothing
end
