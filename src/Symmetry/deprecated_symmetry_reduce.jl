for symred in [
    :symmetry_reduce,
    :symmetry_reduce_serial,
    :symmetry_reduce_parallel
]
    @eval begin
        function $symred(
            hsr::AbstractHilbertSpaceRepresentation,
            symops_and_amplitudes::AbstractArray{<:Tuple{<:AbstractSymmetryOperation, <:Number}},
            ::Type{BT}=DictIndexedVector;
            tol::Real=Base.rtoldefault(Float64)
        ) where {BT<:AbstractIndexedVector}
            Base.depwarn(
                "$($symred)(hsr, symops_and_amplitudes) with an array of (operation, amplitude) tuples is deprecated; " *
                "use $($symred)(hsr, symops, amplitudes) or $($symred)(hsr, irrep_component)",
                $(QuoteNode(symred)),
            )
            symops = [x for (x, y) in symops_and_amplitudes]
            amplitudes = [y for (x, y) in symops_and_amplitudes]
            return $symred(hsr, symops, amplitudes, BT; tol=tol)
        end
    end
end