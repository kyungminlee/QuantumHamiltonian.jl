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

For an operator `op`, return the transformed operator `g op g⁻¹`. The supported operations
are `SitePermutation`, [`LocalGeneralizedPermutation`](@ref), `Phase` (which leaves the
operator as it is), and the products of them. The scalar type of the result is complex
if the operation contains a [`LocalGeneralizedPermutation`](@ref).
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

function symmetry_apply(
    hs::AbstractHilbertSpace,
    perm::LocalGeneralizedPermutation,
    op::PureOperator{S, BR}
) where {S<:Number, BR<:Unsigned}
    if numsites(hs) != length(perm.operations)
        throw(ArgumentError("number of sites should match"))
    end
    S2 = promote_type(S, ComplexF64)
    bitrow, bitcol = op.bitrow, op.bitcol
    amplitude::S2 = op.amplitude
    for (isite, gp) in enumerate(perm.operations)
        sitemask = get_bitmask(hs, isite, BR)
        m = op.bitmask & sitemask
        iszero(m) && continue
        if m != sitemask
            throw(ArgumentError("bitmask of the operator covers site $isite only partially"))
        end
        site = get_site(hs, isite)
        if dimension(site) != length(gp.map)
            throw(ArgumentError("dimension mismatch at site $isite: $(dimension(site)) != $(length(gp.map))"))
        end
        offset = bitoffset(hs, isite)
        r = get_state_index(site, (bitrow & sitemask) >> offset)
        c = get_state_index(site, (bitcol & sitemask) >> offset)
        # g |r⟩⟨c| g⁻¹ = ϕ(r) ϕ(c)* |g(r)⟩⟨g(c)|
        amplitude = gp.phase[r](inv(gp.phase[c])(amplitude))
        bitrow = (bitrow & ~sitemask) | (compress(site, gp.map[r], BR) << offset)
        bitcol = (bitcol & ~sitemask) | (compress(site, gp.map[c], BR) << offset)
    end
    return PureOperator{S2, BR}(op.bitmask, bitrow, bitcol, amplitude)
end

symmetry_apply(::AbstractHilbertSpace, ::Phase, op::PureOperator) = op

function symmetry_apply(
    hs::AbstractHilbertSpace,
    dop::Union{DirectProductOperation, ProductOperation},
    op::PureOperator
)
    for symop in reverse(dop.operations)  # (ABC) O (ABC)⁻¹ = A(B(C O C⁻¹)B⁻¹)A⁻¹
        op = symmetry_apply(hs, symop, op)
    end
    return op
end

function symmetry_apply(hs::AbstractHilbertSpace, p::SemidirectProductOperation, op::PureOperator)
    return symmetry_apply(hs, p.rest, symmetry_apply(hs, p.normal, op))
end


"""
    isinvariant(hs, symop::AbstractSymmetryOperation, op::AbstractOperator)
    isinvariant(hs, symbed::AbstractSymmetryEmbedding, op::AbstractOperator)

Test whether the operator `op` of the Hilbert space `hs` is invariant under the symmetry
operation `symop`, or under every generator of the symmetry embedding `symbed`
(which implies invariance under the whole group).
`hs` may also be a Hilbert space representation, in which case its base space is used.
`op` and the transformed operator are compared through their standard forms ([`canonicalize`](@ref)),
with the default tolerance.

Only operations for which [`symmetry_apply`](@ref) supports operators can be tested.
"""
function isinvariant end

## isinvariant
function isinvariant(
    hs::AbstractHilbertSpace,
    symop::AbstractSymmetryOperation,
    op::AbstractOperator
)
    return isa(canonicalize(op - symmetry_apply(hs, symop, op)), NullOperator)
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