# A work item owns one leaf, including all unpublished photosynthesis trials.
# Keep the layout in Monteith output order so write-back can use the same schema.
const LEAF_OUTPUTS = keys(PSE.outputs_(PB.Monteith()))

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

function _leaf_input(balance, photo, law, env, aPPFD, Ra_SW_f, sky_fraction, d, Ψₗ)
    # The iteration counter is returned in a Float32 matrix alongside fluxes.
    0 < balance.maxiter <= 2^24 || throw(DomainError(balance.maxiter,
        "maxiter must be positive and exactly representable in the leaf output"))
    b = PB.Monteith(Int32(balance.aₛₕ), Int32(balance.aₛᵥ), _leaf_float(balance.ε),
        Int32(balance.maxiter), _leaf_float(balance.ΔT))
    m = PB.Fvcb(_float_fields(photo)...)
    e = (T=_leaf_float(env.T), Cₐ=_leaf_float(env.Cₐ), Rh=_leaf_float(env.Rh),
        P=_leaf_float(env.P), ε=_leaf_float(env.ε), Wind=_leaf_float(env.Wind),
        γ=_leaf_float(env.γ), VPD=_leaf_float(env.VPD), Δ=_leaf_float(env.Δ), ρ=_leaf_float(env.ρ))
    width = _leaf_float(d)
    width > 0 || throw(DomainError(d, "Leaf width must be positive"))
    e.Wind >= 0 || throw(DomainError(env.Wind, "Wind speed must be nonnegative"))
    aPPFD >= 0 || throw(DomainError(aPPFD, "Photon irradiance must be nonnegative"))
    return (; b, m, law=_leaf_law(law), e, aPPFD=_leaf_float(aPPFD),
        Ra_SW_f=_leaf_float(Ra_SW_f), sky_fraction=_leaf_float(sky_fraction),
        d=width, Ψₗ=law isa PB.Tuzet ? _leaf_float(Ψₗ) : 0f0)
end

# The corresponding scalar functions contain Float64 literals. Metal requires
# Float32 throughout the work item, including all intermediate expressions.
_leaf_esat(t) = 0.61375f0 * exp(17.502f0 * t / (t + 240.97f0))

function _leaf_capacity(a, ea, t, tr, hd, ds, r)
    return PB.arrhenius(a, ea, t, tr, r) * (1 + exp((tr * ds - hd) / (tr * r))) /
           (1 + exp((t * ds - hd) / (t * r)))
end

function _leaf_km(t, tr, o, r)
    kc = PB.arrhenius(404.9f0, 79430f0, t, tr, r)
    ko = PB.arrhenius(278.4f0, 36380f0, t, tr, r)
    return kc * (1 + o / ko)
end

function _leaf_boundary(e, Tₗ, d, c)
    gr = 1.58f8 * d^3 * abs(Tₗ - e.T)
    diffusivity = c.Dₕ₀ * (1 + 0.007f0 * e.T)
    return 0.5f0 * diffusivity * gr^0.25f0 / d + 0.003f0 * sqrt(e.Wind / d)
end

function _leaf_longwave(e, Tₗ, b, sky, c)
    return (c.σ * (e.T - c.K₀)^4 - c.σ * (Tₗ - c.K₀)^4) /
           (1 / b.ε + 1 / e.ε - 1) * sky
end

_leaf_coupling(law, s, e, c) = PB.gs_coupling(law, s, e, c)
function _leaf_coupling(law::PB.Medlyn, s, e, c)
    slope = (1 + law.g1 / sqrt(max(1f-9, s.Dₗ))) / s.Cₛ
    return (g0=law.g0, slope=slope, gs_min=law.gs_min)
end

@inline function _leaf_exchange(x, c, Tₗ, Cₛ, Dₗ)
    m = x.m
    Tₖ = Tₗ - c.K₀
    Tᵣₖ = m.Tᵣ - c.K₀
    Γ = PB.Γ_star(Tₖ, Tᵣₖ, c.R)
    Km = _leaf_km(Tₖ, Tᵣₖ, m.O₂, c.R)
    JMax = _leaf_capacity(m.JMaxRef, m.Eₐⱼ, Tₖ, Tᵣₖ, m.Hdⱼ, m.Δₛⱼ, c.R)
    VcMax = _leaf_capacity(m.VcMaxRef, m.Eₐᵥ, Tₖ, Tᵣₖ, m.Hdᵥ, m.Δₛᵥ, c.R)
    Rd = PB.arrhenius(m.RdRef, m.Eₐᵣ, Tₖ, Tᵣₖ, c.R)
    Vⱼ = PB.get_J(x.aPPFD, JMax, m.α, m.θ) / 4
    g = _leaf_coupling(x.law, (; Cₛ, Dₗ, Ψₗ=x.Ψₗ), x.e, c)
    A = PB._try_fvcb_assimilation((VcMax, Vⱼ, Γ, Cₛ, Rd, Km, m.TPURef, g.g0, g.slope, g.gs_min))
    Gₛ = max(g.gs_min, g.g0 + g.slope * A)
    Gₗw = PB.gsc_to_gsw(Gₛ, c.Gsc_to_Gsw)
    Cᵢ = PB._fvcb_ci(Cₛ, A, Gₛ)
    return A, Gₛ, Gₗw, Cᵢ
end

@inline function _leaf_balance(x, c)
    b, e = x.b, x.e
    Tₗ = e.T - 0.2f0
    Cₛ = e.Cₐ
    vapour = _leaf_esat(e.T) * e.Rh
    Dₗ = _leaf_esat(Tₗ) - vapour
    Rn = Ra_LW_f = λE = Cᵢ = A = Gₛ = Gₗw = Gbₕ = Gbc = γˢ = Rbₕ = 0f0
    iter = Int32(0)
    while iter < b.maxiter
        A, Gₛ, Gₗw, Cᵢ = _leaf_exchange(x, c, Tₗ, Cₛ, Dₗ)
        if !(isfinite(A) && isfinite(Gₗw) && Gₗw >= 0)
            # Errors are raised on the host before publishing any row.
            return ntuple(_ -> NaN32, Val(length(LEAF_OUTPUTS)))
        end
        Rsᵥ = 1 / PB.mol_to_ms(Gₗw, e.T, e.P, c.R, c.K₀)
        Ra_LW_f = _leaf_longwave(e, Tₗ, b, x.sky_fraction, c)
        Rn = x.Ra_SW_f + Ra_LW_f
        Gbₕ = _leaf_boundary(e, Tₗ, x.d, c)
        Rbₕ = 1 / Gbₕ
        Rbᵥ = 1 / PB.gbh_to_gbw(Gbₕ, c.Gbₕ_to_Gbₕ₂ₒ)
        Gbc = PB.ms_to_mol(Gbₕ, e.T, e.P, c.R, c.K₀) / c.Gbc_to_Gbₕ
        Cₛ = min(e.Cₐ, e.Cₐ - A / (Gbc * b.aₛᵥ))
        γˢ = PB.γ_star(e.γ, b.aₛₕ, b.aₛᵥ, Rbᵥ, Rsᵥ, Rbₕ)
        λE = PB.latent_heat(Rn, e.VPD, γˢ, Rbₕ, e.Δ, e.ρ, b.aₛₕ, c.Cₚ)
        proposed = e.T + (Rn - λE) / (e.ρ * c.Cₚ * (b.aₛₕ / Rbₕ))

        # As in Monteith.run!, only rejected trials update Tₗ, Dₗ and iter.
        abs(proposed - Tₗ) <= b.ΔT && break
        Tₗ = proposed
        Dₗ = _leaf_esat(Tₗ) - vapour
        iter += Int32(1)
    end
    H = PB.sensible_heat(Rn, e.VPD, γˢ, Rbₕ, e.Δ, e.ρ, b.aₛₕ, c.Cₚ)
    return (Tₗ, Rn, Ra_LW_f, H, λE, Cₛ, Cᵢ, A, Gₛ, Gₗw, Gbₕ, Dₗ, Gbc, Float32(iter))
end

@kernel function _leaf_kernel!(output, inputs, constants)
    i = @index(Global, Linear)
    @inbounds begin
        result = _leaf_balance(inputs[i], constants)
        for j in 1:length(LEAF_OUTPUTS)
            output[i, j] = result[j]
        end
    end
end
