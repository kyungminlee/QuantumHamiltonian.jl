export symmetry_apply
export isinvariant

using GroupTools
# import LatticeTools.AbstractSpaceSymmetryOperationEmbedding
import LatticeTools.SymmetryEmbedding

## AbstractSpaceSymmetryOperationEmbedding

"""
    symmetry_apply(hs, symop, bitrep::Unsigned, amplitude=1)
    symmetry_apply(hs, symop, op::AbstractOperator)

Apply the symmetry operation `symop` to a basis state or to an operator of the Hilbert space `hs`.
`hs` may also be a Hilbert space representation, in which case its base space is used.

For a basis state with binary representation `bitrep` and amplitude `amplitude`,
return the tuple `(new_bitrep, new_amplitude)`. The supported operations are
- `SitePermutation`: the local state of site `i` is moved to site `permutation(i)`,
- [`GlobalBitFlip`](@ref): all the bits are flipped (only for [`HilbertSpace`](@ref)),
- [`LocalGeneralizedPermutation`](@ref): the local state of each site is permuted, and the amplitude is multiplied by the phase,
- `Phase`: the amplitude is multiplied by the phase,
- `DirectProductOperation`, `ProductOperation`: the factors are applied from right to left,
- `SemidirectProductOperation`: the normal part, then the rest, is applied.

For an operator, return the transformed operator. Only `SitePermutation` is supported.
"""
function symmetry_apply end

### generic symmetry operations for NullOperator and SumOperator
function symmetry_apply(
    hs::AbstractHilbertSpace,
    symop::AbstractSymmetryOperation,
    op::NullOperator
)
    return op
end

function symmetry_apply(
    hs::AbstractHilbertSpace,
    symop::AbstractSymmetryOperation,
    op::SumOperator
)
    terms = collect(symmetry_apply(hs, symop, t) for t in op.terms)
    return SumOperator(terms)
end

function symmetry_apply(
    hs::AbstractHilbertSpace,
    dop::DirectProductOperation,
    bitrep::Unsigned,
    amplitude::Number=one(Int)
)
    # assumption is that the operations commute.
    for op in reverse(dop.operations)  # (ABC)(ψ) = A(B(C(ψ)))
        bitrep, amplitude = symmetry_apply(hs, op, bitrep, amplitude)
    end
    return (bitrep, amplitude)
end

function symmetry_apply(
    hs::AbstractHilbertSpace,
    dop::ProductOperation,
    bitrep::Unsigned,
    amplitude::Number=one(Int)
)
    for op in reverse(dop.operations)  # (ABC)(ψ) = A(B(C(ψ)))
        bitrep, amplitude = symmetry_apply(hs, op, bitrep, amplitude)
    end
    return (bitrep, amplitude)
end

function symmetry_apply(
    hs::AbstractHilbertSpace,
    p::SemidirectProductOperation,
    bitrep::Unsigned,
    amplitude::Number=one(Int)
)
    (bitrep, amplitude) = symmetry_apply(hs, p.normal, bitrep, amplitude)
    (bitrep, amplitude) = symmetry_apply(hs, p.rest, bitrep, amplitude)
    return (bitrep, amplitude)
end


## Permutation
### Binary Representation
function symmetry_apply(
    hs::AbstractHilbertSpace,
    permutation::SitePermutation,
    bitrep::BR,
    amplitude::Number=one(Int)
) where {BR<:Unsigned}
    out = zero(BR)
    for (i, j) in enumerate(permutation.permutation.map)
        out |= ( (bitrep >> bitoffset(hs, i)) & make_bitmask(bitwidth(hs, i)) ) << bitoffset(hs, j)
    end
    return (out, amplitude)
end

function symmetry_apply(
    ::AbstractHilbertSpace,
    phase::Phase,
    bitrep::Unsigned,
    amplitude::Number=one(Int)
)
    return (bitrep, phase(amplitude))
end


function symmetry_apply(
    hs::AbstractHilbertSpace,
    perm::LocalGeneralizedPermutation{A},
    bitrep::Unsigned,
    amplitude::Number=one(Int)
) where {A}
    @boundscheck let
        if length(hs.sites) != length(perm.operations)
            throw(ArgumentError("number of sites should match"))
        end
        for (isite, (site, op)) in enumerate(zip(hs.sites, perm.operations))
            if dimension(site) != length(op.map)
                throw(ArgumentError("dimension mismatch at site $isite: $(dimension(site)) != $(length(op.map))"))
            end
        end
    end
    indexarray = extract(hs, bitrep)
    new_indexarray = CartesianIndex([
        let 
            istate_new, amplitude = op(istate, amplitude)
            istate_new
        end
        for (istate, op) in zip(indexarray.I, perm.operations)
    ]...)
    return (compress(hs, new_indexarray), amplitude)
end


### Operator
function symmetry_apply(
    hs::AbstractHilbertSpace,
    permutation::SitePermutation,
    op::PureOperator{S, BR}
) where {S<:Number, BR<:Unsigned}
    bm, _ = symmetry_apply(hs, permutation, op.bitmask)
    br, _ = symmetry_apply(hs, permutation, op.bitrow)
    bc, _ = symmetry_apply(hs, permutation, op.bitcol)
    am = op.amplitude
    return PureOperator{S, BR}(bm, br, bc, am)
end


"""
    isinvariant(hs, symop::AbstractSymmetryOperation, op::AbstractOperator)
    isinvariant(hs, symbed::AbstractSymmetryEmbedding, op::AbstractOperator)

Test whether the operator `op` of the Hilbert space `hs` is invariant under the symmetry
operation `symop`, or under every generator of the symmetry embedding `symbed`
(which implies invariance under the whole group).
`hs` may also be a Hilbert space representation, in which case its base space is used.
The comparison is exact, i.e. `op` and the transformed operator must be equal after [`simplify`](@ref).

Only operations for which [`symmetry_apply`](@ref) supports operators can be tested.
"""
function isinvariant end

## isinvariant
function isinvariant(
    hs::AbstractHilbertSpace,
    symop::AbstractSymmetryOperation,
    op::AbstractOperator
)
    return simplify(op - symmetry_apply(hs, symop, op)) == NullOperator()
end

function isinvariant(
    hs::AbstractHilbertSpace,
    symbed::AbstractSymmetryEmbedding,
    op::AbstractOperator
)
    return all(isinvariant(hs, g, op) for g in generator_elements(symbed))
end

function isinvariant(
    hs::AbstractHilbertSpace,
    symbed::SymmorphicSymmetryEmbedding,
    op::AbstractOperator
)
    return (
        all(isinvariant(hs, g, op) for g in generator_elements(symbed.normal)) &&
        all(isinvariant(hs, g, op) for g in generator_elements(symbed.rest))
    )
end


symmetry_apply(hsr::AbstractHilbertSpaceRepresentation, args...; kwargs...) = symmetry_apply(basespace(hsr), args...; kwargs...)
isinvariant(hsr::AbstractHilbertSpaceRepresentation, args...; kwargs...) = isinvariant(basespace(hsr), args...; kwargs...)