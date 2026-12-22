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
_leaf_law(m::PB.Medlyn) = PB.Medlyn(_float_fields(m)...)
_leaf_law(m::PB.ConstantGs) = PB.ConstantGs(_float_fields(m)...)
_leaf_law(m::PB.Tuzet) = PB.Tuzet(_float_fields(m)...)

function _leaf_constants(c)
    # Scalar Monteith uses the default conversion in gbh_to_gbw(Gbₕ).
    return (R=_leaf_float(c.R), K₀=_leaf_float(c.K₀), σ=_leaf_float(c.σ),
        Dₕ₀=_leaf_float(c.Dₕ₀), Cₚ=_leaf_float(c.Cₚ),
        Gbₕ_to_Gbₕ₂ₒ=Float32(PM.Constants().Gbₕ_to_Gbₕ₂ₒ),
        Gbc_to_Gbₕ=_leaf_float(c.Gbc_to_Gbₕ), Gsc_to_Gsw=_leaf_float(c.Gsc_to_Gsw))
end

function _leaf_tree(balance, photo, law)
    0 < balance.maxiter <= typemax(Int32) || throw(DomainError(balance.maxiter,
        "maxiter must be positive and exactly representable in the leaf output"))
    b = PB.Monteith(Int32(balance.aₛₕ), Int32(balance.aₛᵥ), _leaf_float(balance.ε),
        Int32(balance.maxiter), _leaf_float(balance.ΔT))
    m = PB.Fvcb(_float_fields(photo)...)
    conductance = PSE.KernelModel(_leaf_law(law))
    photosynthesis = PSE.KernelModel(m; stomatal_conductance=conductance)
    return PSE.KernelModel(b; photosynthesis)
end

function _leaf_input(balance, photo, law, env, aPPFD, Ra_SW_f, sky_fraction, d, Ψₗ)
    model = _leaf_tree(balance, photo, law)
    return _leaf_input(model, env, aPPFD, Ra_SW_f, sky_fraction, d, law isa PB.Tuzet ? Ψₗ : nothing)
end

function _leaf_weather(env)
    e = (T=_leaf_float(env.T), Cₐ=_leaf_float(env.Cₐ), Rh=_leaf_float(env.Rh),
        P=_leaf_float(env.P), ε=_leaf_float(env.ε), Wind=_leaf_float(env.Wind),
        γ=_leaf_float(env.γ), VPD=_leaf_float(env.VPD), Δ=_leaf_float(env.Δ), ρ=_leaf_float(env.ρ))
    e.Wind >= 0 || throw(DomainError(env.Wind, "Wind speed must be nonnegative"))
    return e
end

function _leaf_values(aPPFD, Ra_SW_f, sky_fraction, d, Ψₗ)
    width = _leaf_float(d)
    width > 0 || throw(DomainError(d, "Leaf width must be positive"))
    aPPFD >= 0 || throw(DomainError(aPPFD, "Photon irradiance must be nonnegative"))
    return (; aPPFD=_leaf_float(aPPFD), Ra_SW_f=_leaf_float(Ra_SW_f),
        sky_fraction=_leaf_float(sky_fraction), d=width, Ψₗ=isnothing(Ψₗ) ? 0f0 : _leaf_float(Ψₗ))
end

function _leaf_input(model, env, aPPFD, Ra_SW_f, sky_fraction, d, Ψₗ)
    status = merge(EMPTY_LEAF, _leaf_values(aPPFD, Ra_SW_f, sky_fraction, d, Ψₗ))
    return (; model, status, environment=_leaf_weather(env))
end
