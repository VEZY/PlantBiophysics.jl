# A work item owns one leaf, including all unpublished photosynthesis trials.
# Keep the layout in Monteith output order so write-back can use the same schema.
const LEAF_OUTPUTS = keys(PSE.outputs_(PB.Monteith()))
const EMPTY_LEAF = NamedTuple{LEAF_OUTPUTS}(map(values(PSE.outputs_(PB.Monteith()))) do x
    x isa Integer ? Int32(0) : NaN32
end)

# The kernel shares the three scalar run! methods. Only device-specific
# precision and error handling live here. PlantMeteo.e_sat uses Float64.
PB._leaf_esat(::PSE.KernelContext, T::Float32) =
    0.61375f0 * exp((17.502f0 * T) / (T + 240.97f0))
PB._leaf_gbw(::PSE.KernelContext, Gbₕ, constants) = PB.gbh_to_gbw(Gbₕ, constants.Gbₕ_to_Gbₕ₂ₒ)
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

function _leaf_model(m::PB.Monteith{<:LeafFloat,<:Integer})
    0 < m.maxiter <= typemax(Int32) || throw(DomainError(m.maxiter,
        "maxiter must be positive and exactly representable in the leaf output"))
    return PB.Monteith(Int32(m.aₛₕ), Int32(m.aₛᵥ), _leaf_float(m.ε),
        Int32(m.maxiter), _leaf_float(m.ΔT))
end

function _leaf_constants(c)
    # Scalar Monteith uses the default conversion in gbh_to_gbw(Gbₕ).
    return (R=_leaf_float(c.R), K₀=_leaf_float(c.K₀), σ=_leaf_float(c.σ),
        Dₕ₀=_leaf_float(c.Dₕ₀), Cₚ=_leaf_float(c.Cₚ),
        Gbₕ_to_Gbₕ₂ₒ=Float32(PM.Constants().Gbₕ_to_Gbₕ₂ₒ),
        Gbc_to_Gbₕ=_leaf_float(c.Gbc_to_Gbₕ), Gsc_to_Gsw=_leaf_float(c.Gsc_to_Gsw))
end

function _leaf_weather(env)
    e = (T=_leaf_float(env.T), Cₐ=_leaf_float(env.Cₐ), Rh=_leaf_float(env.Rh),
        P=_leaf_float(env.P), ε=_leaf_float(env.ε), Wind=_leaf_float(env.Wind),
        γ=_leaf_float(env.γ), VPD=_leaf_float(env.VPD), Δ=_leaf_float(env.Δ), ρ=_leaf_float(env.ρ))
    e.Wind >= 0 || throw(DomainError(env.Wind, "Wind speed must be nonnegative"))
    return e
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
function _leaf_inputs(::PB.Fvcb, s)
    s.aPPFD isa LeafValue || return nothing
    s.aPPFD >= 0 || throw(DomainError(s.aPPFD, "Photon irradiance must be nonnegative"))
    return (aPPFD=_leaf_float(s.aPPFD),)
end
_leaf_inputs(::PB.Tuzet, s) = s.Ψₗ isa LeafValue ? (Ψₗ=_leaf_float(s.Ψₗ),) : nothing
_leaf_inputs(::Union{PB.ConstantAGs,PB.Medlyn,PB.ConstantGs}, s) = NamedTuple()
