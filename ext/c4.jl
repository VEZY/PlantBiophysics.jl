# Project only parameters. The scalar implementation solves the same
# mesophyll and stomatal balances for every work item.
function _leaf_model(m::PB.C4Raw{<:LeafFloat})
    gmRef = isinf(m.gmRef) ? Inf32 : _leaf_float(m.gmRef)
    return PB.C4Raw(; VcMaxRef=_leaf_float(m.VcMaxRef), VpMaxRef=_leaf_float(m.VpMaxRef),
        Vpr=_leaf_float(m.Vpr), JMaxOpt=_leaf_float(m.JMaxOpt), RdRef=_leaf_float(m.RdRef),
        gbs=_leaf_float(m.gbs), fcyc=_leaf_float(m.fcyc), O₂=_leaf_float(m.O₂), gmRef)
end
_leaf_model(m::PB.C4{<:LeafFloat}) = PB.C4(_leaf_model(m.base))

# Standalone C4 and C4Raw use _photo_inputs. Inside Monteith the coupled
# solver receives Tₗ and Cₛ from the parent. C4Raw requires prescribed Cᵢ
# and does not provide the water conductance needed by the energy balance.
_leaf_inputs(::PB.C4, s) = _project_fields(s, (:aPPFD,))
_leaf_inputs(::PB.C4Raw, s) = nothing

@inline function PB._c4_error(error, context::PSE.KernelContext)
    context.status.A = NaN32
    # Abort any enclosing energy iteration even if an earlier trial
    # already supplied a valid water conductance. C4Raw writes only A.
    if hasproperty(context.calls, :stomatal_conductance)
        context.status.Gₗw = NaN32
    end
    return nothing
end
