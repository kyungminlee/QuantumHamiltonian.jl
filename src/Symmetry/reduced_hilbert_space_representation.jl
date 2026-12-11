export ReducedHilbertSpaceRepresentation
export bintype
export symmetry_reduce, symmetry_unreduce
export get_basis_list, get_basis_iterator, get_basis_state, get_basis_index_amplitude

"""
    ReducedHilbertSpaceRepresentation{HSR, BR, C}

Representation of the symmetry-reduced hilbert space, i.e. of the subspace of the
parent representation `parent::HSR` that transforms as one row of an irreducible
representation of a symmetry group. It is constructed by [`symmetry_reduce`](@ref) from a
list of symmetry operations and their amplitudes, which have to be monomial (every amplitude
has norm 1 or 0). This covers the irreps of Abelian groups such as the translation group,
and the components of the tabulated point-group and symmorphic space-group irreps
(see `get_irrep_iterator` of LatticeTools). For a sector whose amplitudes are
general, see [`symmetry_projection`](@ref).

Each basis state is the normalized projection of a representative basis state of the parent
(`basis`). `basis_mapping_index` and `basis_mapping_amplitude` have the dimension of the
parent, and hold for each parent basis state the index of the reduced basis state that
contains it (or -1) and its amplitude there.

A reduced representation cannot be reduced again: `symmetry_reduce` with symmetry
operations or an irrep component throws an `ArgumentError` when given a
`ReducedHilbertSpaceRepresentation`. (`symmetry_reduce(rhsr, vector)`, which maps a vector
of the parent into the reduced space, is a different method.) To reduce by a larger
group, reduce the unreduced representation by all of its operations at once.
"""
struct ReducedHilbertSpaceRepresentation{
    HSR<:AbstractHilbertSpaceRepresentation,
    BR<:Unsigned,
    C<:Number,
    IV<:AbstractIndexedVector{BR}
}<:AbstractHilbertSpaceRepresentation{BR, C}
    parent::HSR
    basis::IV
    basis_mapping_index::Vector{Int} # has size of parent dimension. each index item contains index at reduced basis, or -1 if not included
    basis_mapping_amplitude::Vector{C}

    function ReducedHilbertSpaceRepresentation(
        hsr::HSR,
        basis::IV,
        basis_mapping_index::Vector{Int},
        basis_mapping_amplitude::Vector{C}
    ) where {HSR<:AbstractHilbertSpaceRepresentation, BR<:Unsigned, C<:Number, IV<:AbstractIndexedVector{BR}}
        return new{HSR, BR, C, IV}(hsr, basis, basis_mapping_index, basis_mapping_amplitude)
    end
end


Base.valtype(::Type{ReducedHilbertSpaceRepresentation{HSR, BR, C, IV}}) where {HSR, BR, C, IV} = C
scalartype(::Type{ReducedHilbertSpaceRepresentation{HSR, BR, C, IV}}) where {HSR, BR, C, IV} = C
bintype(::Type{ReducedHilbertSpaceRepresentation{HSR, BR, C, IV}}) where {HSR, BR, C, IV} = BR


basespace(lhs::ReducedHilbertSpaceRepresentation) = basespace(lhs.parent)


"""
    get_basis_list(hsr::ReducedHilbertSpaceRepresentation)

Return the list of representative basis states of the parent, one for each basis state of
the reduced representation, in the order of the reduced basis.
"""
get_basis_list(hsr::ReducedHilbertSpaceRepresentation) = collect(hsr.basis)


"""
    get_basis_iterator(hsr::ReducedHilbertSpaceRepresentation)

Return an iterator over the representative basis states. See [`get_basis_list`](@ref).
"""
get_basis_iterator(hsr::ReducedHilbertSpaceRepresentation) = (x for x in hsr.basis)


@inline function get_basis_state(hsr::ReducedHilbertSpaceRepresentation, index::Integer)
    return hsr.basis[index]
end

@inline function get_basis_index_amplitude(hsr::ReducedHilbertSpaceRepresentation{HSR, BR, C, IV}, bvec::Unsigned) where {HSR, BR, C, IV}
    i, a = get_basis_index_amplitude(hsr.parent, bvec)
    if i <= 0
        return (index=i, amplitude=zero(C))
    else
        return (index=hsr.basis_mapping_index[i], amplitude=hsr.basis_mapping_amplitude[i] * a)
    end
end


"""
    dimension(arg::ReducedHilbertSpaceRepresentation{HSR, BR, C}) -> Int

Dimension of the given reduced hilbert space representation, i.e. number of basis elements.
"""
dimension(arg::ReducedHilbertSpaceRepresentation) = length(arg.basis)
