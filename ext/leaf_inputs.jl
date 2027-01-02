# A work item owns a single object, including its unpublished local trials.
function _device_outputs(model)
    outputs = PSE.outputs_(model)
    return NamedTuple{keys(outputs)}(map(values(outputs)) do x
        x isa Integer ? Int32(0) : NaN32
    end)
end

const EMPTY_LEAF = _device_outputs(PB.Monteith())
const LEAF_OUTPUTS = keys(EMPTY_LEAF)

# The kernel shares the scalar run! methods. Only device-specific
# precision and error handling live here. PlantMeteo.e_sat uses Float64.
PB._leaf_esat(::PSE.KernelContext, T::Float32) =
    0.61375f0 * exp((17.502f0 * T) / (T + 240.97f0))
PB._leaf_assimilation(::PSE.KernelContext, values::Vararg{Float32,10}) =
    PB._try_fvcb_assimilation(values)
PB._check_balance(::PSE.KernelContext, iter, maxiter) = nothing
function PB._invalid_water_conductance(::PSE.KernelContext, status)
    status.Gₗw = NaN32
    return nothing
end

# Pack only scalar state on the host. Model parameters can differ between rows
# without introducing a runtime branch on the stomatal model on the device.
function _leaf_float(x)
    y = Float32(x)
    isfinite(y) || throw(DomainError(x, "Leaf inputs must be finite in Float32"))
    return y
end

_float_fields(m) = ntuple(i -> _leaf_float(getfield(m, i)), Val(fieldcount(typeof(m))))

# Convert parameters one model at a time. PlantSimEngine supplies the tree
# and declines the complete batch if any child has no supported projection.
const LeafFloat = Union{Float32,Float64}
# Only the calls declared by the scalar method execute. An extra alias in
# a ModelSpec must not be recorded as an executed trial.
_leaf_model(m, names) = names == keys(PSE.dep(m)) ? _leaf_model(m) : nothing
_leaf_model(m) = nothing
_leaf_model(m::PB.Medlyn{<:LeafFloat}) = PB.Medlyn(_float_fields(m)...)
_leaf_model(m::PB.ConstantGs{<:LeafFloat}) = PB.ConstantGs(_float_fields(m)...)
_leaf_model(m::PB.Tuzet{<:LeafFloat}) = PB.Tuzet(_float_fields(m)...)
_leaf_model(m::PB.Fvcb{<:LeafFloat}) = PB.Fvcb(_float_fields(m)...)
_leaf_model(m::PB.ConstantAGs{<:LeafFloat}) = PB.ConstantAGs(_leaf_float(m.A))

# Buckley takes a prescribed carbon state. It cannot supply an affine
# stomatal law as a child of FvCB or C4.
_leaf_model(m::PB.Buckley{<:LeafFloat}) = PB.Buckley(
    Emax_mmol=_leaf_float(m.Emax_mmol), p_nmol=_leaf_float(m.p_nmol), b0=_leaf_float(m.b0))
_inputs_for(::PB.Buckley) = _buckley_inputs
function _buckley_inputs(m, s)
    fields = _external_inputs(m, s)
    isnothing(fields) && return nothing
    # Distinct assimilation rates can round to the same device value.
    s.A <= s.Aₘ && s.Dₗ >= 0 ||
        throw(DomainError((s.A, s.Aₘ, s.Dₗ), "Buckley requires A ≤ Aₘ and nonnegative Dₗ"))
    return fields
end
_leaf_inputs(::PB.Buckley, s) = nothing
function PB._buckley_failure(status, ::PSE.KernelContext, gsw)
    status.Gₗw = NaN32
    return nothing
end

_leaf_model(m::PB.SteadyLeafEnergy{<:LeafFloat}) =
    PB.SteadyLeafEnergy(aₛₕ=m.aₛₕ, aₛᵥ=m.aₛᵥ, ε=_leaf_float(m.ε))
_leaf_inputs(m::PB.SteadyLeafEnergy, s) = _external_inputs(m, s)
function PB._steady_failure(s, ::PSE.KernelContext, residual)
    s.Rn = NaN32
    return nothing
end

function _leaf_model(m::PB.Monteith{<:LeafFloat,<:Integer})
    0 < m.maxiter <= typemax(Int32) || throw(DomainError(m.maxiter,
        "maxiter must be positive and exactly representable in the leaf output"))
    return PB.Monteith(Int32(m.aₛₕ), Int32(m.aₛᵥ), _leaf_float(m.ε),
        Int32(m.maxiter), _leaf_float(m.ΔT))
end

function _leaf_constants(c)
    return (J_to_umol=_leaf_float(c.J_to_umol), R=_leaf_float(c.R), K₀=_leaf_float(c.K₀), σ=_leaf_float(c.σ),
        Dₕ₀=_leaf_float(c.Dₕ₀), Cₚ=_leaf_float(c.Cₚ), Mₕ₂ₒ=_leaf_float(c.Mₕ₂ₒ),
        Gbₕ_to_Gbₕ₂ₒ=_leaf_float(c.Gbₕ_to_Gbₕ₂ₒ),
        Gbc_to_Gbₕ=_leaf_float(c.Gbc_to_Gbₕ), Gsc_to_Gsw=_leaf_float(c.Gsc_to_Gsw))
end

# Pack only external inputs. Assimilation, surface CO₂ and leaf temperature
# are supplied by the scalar models inside the same private state.
const LeafValue = Union{Integer,LeafFloat}
function _leaf_inputs(::PB.Monteith, s)
    all(x -> x isa LeafValue, (s.Ra_SW_f, s.sky_fraction, s.d)) || return nothing
    width = _leaf_float(s.d)
    width > 0 || throw(DomainError(s.d, "Leaf width must be positive"))
    return (Ra_SW_f=_leaf_float(s.Ra_SW_f), sky_fraction=_leaf_float(s.sky_fraction), d=width)
end
function _leaf_inputs(::Union{PB.Fvcb,PB.FvcbIter,Transport}, s)
    s.aPPFD isa LeafValue || return nothing
    s.aPPFD >= 0 || throw(DomainError(s.aPPFD, "Photon irradiance must be nonnegative"))
    return (aPPFD=_leaf_float(s.aPPFD),)
end
_leaf_inputs(::PB.Tuzet, s) = s.Ψₗ isa LeafValue ? (Ψₗ=_leaf_float(s.Ψₗ),) : nothing
_leaf_inputs(::Union{PB.ConstantAGs,PB.Medlyn,PB.ConstantGs}, s) = NamedTuple()
_leaf_inputs(m::PB.CuticularConductance, s) = _leaf_inputs(m.stomata, s)

# Standalone processes read the fields their parent would otherwise supply.
# A photosynthesis root owns A and sometimes Cₛ, so its stomatal child
# contributes only the missing external drivers. Keep each field unique.
function _project_fields(source, names)
    vals = map(name -> getproperty(source, name), names)
    all(x -> x isa LeafValue, vals) || return nothing
    return NamedTuple{names}(map(_leaf_float, vals))
end
_external_inputs(m, s) = _project_fields(s, keys(PSE.inputs_(m)))
_photo_inputs(m::Photosynthesis, s) = _external_inputs(m, s)
_photo_inputs(::PB.Medlyn, s) = _project_fields(s, (:Dₗ,))
_photo_inputs(m::PB.CuticularConductance, s) = _photo_inputs(m.stomata, s)
_photo_inputs(m, s) = _leaf_inputs(m, s)
_inputs_for(::Photosynthesis) = _photo_inputs
_inputs_for(::Stomata) = _external_inputs
_inputs_for(m) = _leaf_inputs

_leaf_model(m::PB.ConstantA{<:LeafFloat}) = PB.ConstantA(_leaf_float(m.A))
# Only assimilation is computed. Monteith needs prescribed conductance
# for these pairings, so preserve the scalar energy-only contract.
_leaf_inputs(::Union{PB.ConstantA,PB.FvcbRaw}, s) = nothing

# Carry each organ's accepted temperature and film across launches.
_leaf_model(m::PB.SurfaceEnergy{<:LeafFloat}) = PB.SurfaceEnergy(_float_fields(m)...)
_leaf_inputs(::PB.SurfaceEnergy, s) =
    _project_fields(s, (:Ra_SW_f, :Ri_LW_f, :Gbₕ, :water_input, :surface_water, :organ_temperature_C))
function _sample_model(::PB.SurfaceEnergy, env)
    sample = _project_fields(env, (:T, :e, :ρ, :λ))
    isnothing(sample) && return nothing
    return (; sample..., duration=_leaf_float(PM.positive_duration_seconds(env.duration)))
end
PB._surface_seconds(env, ::PSE.KernelContext) = env.duration
function PB._surface_failure(s, ::PSE.KernelContext, residual)
    s.Rn = NaN32
    return nothing
end

function _leaf_model(m::PB.CuticularConductance{M,<:LeafFloat}) where {M}
    # The wrapper itself evaluates an affine coupling, even as a root.
    m.stomata isa PB.Buckley && return nothing
    inner = _leaf_model(m.stomata)
    isnothing(inner) && return nothing
    return PB.CuticularConductance(inner; gcw=_leaf_float(m.gcw), co2_ratio=_leaf_float(m.co2_ratio))
end

function _leaf_model(m::Transport)
    base = _leaf_model(m.base)
    isnothing(base) && return nothing
    m.gm isa LeafFloat || return nothing
    # Inf is the model's explicit no-mesophyll-resistance limit.
    gm = m.gm == Inf ? Inf32 : _leaf_float(m.gm)
    gm > 0 || throw(DomainError(m.gm, "gm must remain positive in Float32"))
    return _transport_model(m, base, gm)
end
_transport_model(::PB.FvcbMarquez, base, gm) = PB.FvcbMarquez(; base, gm)
_transport_model(::PB.FvcbRectangularMarquez, base, gm) = PB.FvcbRectangularMarquez(; base, gm)
_transport_model(m::PB.JohnsonBerry, base, gm) = PB.JohnsonBerry(; base, gm,
    Cb6fMaxRef=_leaf_float(m.Cb6fMaxRef), nL_ref=_leaf_float(m.nL_ref), nC_ref=_leaf_float(m.nC_ref))
_transport_model(m::PB.JohnsonBerryThermal, base, gm) = PB.JohnsonBerryThermal(; base, gm,
    Cb6fMaxRef=_leaf_float(m.Cb6fMaxRef), nL_ref=_leaf_float(m.nL_ref), nC_ref=_leaf_float(m.nC_ref),
    Eₐb=_leaf_float(m.Eₐb), Hd_eff=_leaf_float(m.Hd_eff), Δₛ_eff=_leaf_float(m.Δₛ_eff))

_leaf_model(m::PB.Q10MaintenanceRespiration{<:LeafFloat}) =
    PB.Q10MaintenanceRespiration(_float_fields(m)...)
function _leaf_inputs(m::PB.Q10MaintenanceRespiration, s)
    fields = _external_inputs(m, s)
    isnothing(fields) && return nothing
    fields.structural_mass_gDM >= 0 || throw(ArgumentError("Negative organ dry mass"))
    return fields
end

@inline function PSE.run!(m::PB.Q10MaintenanceRespiration, s, env, c, ::PSE.KernelContext)
    daily, rate = PB._maintenance_rates(m, s.structural_mass_gDM, s.organ_temperature_C)
    s.Rm_gCH2O_per_day_at_T = s.organ_temperature_C > c.K₀ ? daily : NaN32
    s.Rm_CO2_umol_s = rate
    return nothing
end

function PB._transport_failure(error, ::PSE.KernelContext, status)
    status.A = NaN32
    status.Gₗw = NaN32
    return nothing
end

# As on the host, a bare stomatal model is invalid for transport. The
# non-finite marker is rejected before any row in the batch is published.
PB._transport_cuticle(::Union{PB.Medlyn,PB.Tuzet,PB.ConstantGs}, ::PSE.KernelContext) =
    (NaN32, NaN32)
