_leaf_model(m::PB.Beer{<:LeafFloat}) = PB.Beer(_leaf_float(m.k))
_leaf_model(m::PB.BeerShortwave{<:LeafFloat}) = PB.BeerShortwave(_float_fields(m)...)
_leaf_model(m::PB.ConstantAbsorption{<:LeafFloat}) = PB.ConstantAbsorption(_float_fields(m)...)
_leaf_model(m::Union{PB.GroundToMeanLeafPPFD,PB.GroundToMeanLeafShortwave}) = m

_leaf_inputs(::Union{PB.Beer,PB.BeerShortwave}, s) = _project_fields(s, (:LAI,))
_leaf_inputs(::PB.ConstantAbsorption, s) = NamedTuple()

# Validate all rows before launch using the same domain checks as scalar run!.
# Check the divisor after narrowing because a small positive LAI can round to zero.
function _mean_leaf_inputs(m, s, name)
    flux = getproperty(s, name)
    s.LAI isa LeafValue && flux isa LeafValue || return nothing
    lai = PB._finite_positive_lai(_leaf_float(s.LAI), m)
    radiation = _leaf_float(PB._finite_nonnegative_radiation(name, flux, m))
    return NamedTuple{(:LAI, name)}((lai, radiation))
end
_leaf_inputs(m::PB.GroundToMeanLeafPPFD, s) = _mean_leaf_inputs(m, s, :aPPFD_ground)
_leaf_inputs(m::PB.GroundToMeanLeafShortwave, s) = _mean_leaf_inputs(m, s, :Ra_SW_f_ground)

function _sample_model(m::PB.ConstantAbsorption, env)
    fields = _project_fields(env, keys(PSE.environment_inputs_(m)))
    isnothing(fields) && return nothing
    PB._finite_nonnegative_radiation(:Ri_PAR_f, env.Ri_PAR_f, m)
    PB._finite_nonnegative_radiation(:Ri_NIR_f, env.Ri_NIR_f, m)
    return fields
end

# The device receives only the scalar values checked above.
PB._finite_positive_lai(lai::Float32, model, ::PSE.KernelContext) = lai
PB._finite_nonnegative_radiation(::Symbol, flux::Float32, model, ::PSE.KernelContext) = flux
