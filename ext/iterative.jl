_leaf_model(m::PB.FvcbRaw{<:LeafFloat}) = PB.FvcbRaw(_float_fields(m)...)

function _leaf_model(m::PB.FvcbIter{<:LeafFloat})
    # Keep the iteration count integral, including when it exceeds the
    # exact integer range of Float32. Only the biochemical fields and
    # convergence tolerance need floating-point conversion.
    m.iter_A_max > 0 || return nothing
    fields = ntuple(Val(fieldcount(typeof(m)))) do i
        x = getfield(m, i)
        x isa Integer ? x : _leaf_float(x)
    end
    return PB.FvcbIter(fields...)
end
