export HilbertSpaceRepresentation
export basespace
export dimension
export get_basis, get_basis_list, get_basis_iterator, get_basis_state, get_basis_index_amplitude
export represent, represent_array, represent_dict


"""
    HilbertSpaceRepresentation{BR, HS, BasisType} <: AbstractHilbertSpaceRepresentation{BR, Bool}
    HilbertSpaceRepresentation(hilbert_space, basis::AbstractIndexedVector{BR})

Representation of a Hilbert space with an explicit list of basis states, each of which is a
single binary representation. It is usually constructed with [`represent`](@ref).

`BR` must have at least one more bit than the Hilbert space (the most significant bit is
kept free to detect overflow); an `ArgumentError` is thrown otherwise.

# Fields
- `hilbert_space::HS`: the base Hilbert space
- `basis::BasisType`: the basis states, with a lookup from a state to its index
"""
struct HilbertSpaceRepresentation{
    BR<:Unsigned,
    HS<:AbstractHilbertSpace,
    BasisType<:AbstractIndexedVector{BR},
}<:AbstractHilbertSpaceRepresentation{BR, Bool}

    hilbert_space::HS
    basis::BasisType

    function HilbertSpaceRepresentation(
        hilbert_space::AbstractHilbertSpace,
        basis::BT,
    ) where {BR<:Unsigned, BT<:AbstractIndexedVector{BR}}
        if sizeof(BR)*8 <= bitwidth(hilbert_space)
            # equality added such that the MSB checks overflow
            throw(ArgumentError(
                "type $(BR) not enough to represent the hilbert space"*
                " (need $(bitwidth(hilbert_space)) bits)"
            ))
        end
        hs = basespace(hilbert_space)
        HS = typeof(hs)
        return new{BR, HS, BT}(hs, basis)
    end
end


basespace(lhs::HilbertSpaceRepresentation) = lhs.hilbert_space
basespace(::Type{<:HilbertSpaceRepresentation{BR, HS, BT}}) where {BR, HS, BT} = HS


"""
    dimension

Dimension of the Concrete Hilbert space, i.e. number of basis vectors.
"""
dimension(hsr::HilbertSpaceRepresentation) = length(hsr.basis)


function Base.:(==)(lhs::HilbertSpaceRepresentation, rhs::HilbertSpaceRepresentation)
    return basespace(lhs) == basespace(rhs) && (lhs.basis == rhs.basis)
end


"""
    get_basis(hsr::HilbertSpaceRepresentation)

Return the basis of `hsr` as it is stored, i.e. an [`AbstractIndexedVector`](@ref) of the
binary representations of the basis states. No copy is made.
See also [`get_basis_list`](@ref), which returns a `Vector`.
"""
get_basis(hsr::HilbertSpaceRepresentation) = hsr.basis


get_basis_list(hsr::HilbertSpaceRepresentation) = collect(hsr.basis)
get_basis_iterator(hsr::HilbertSpaceRepresentation) = (x for x in hsr.basis)


"""
    get_basis_state(hsr, index)

Get the basis state representation at index.
"""
get_basis_state(hsr::HilbertSpaceRepresentation, index::Integer) = hsr.basis[index]


"""
    get_basis_index_amplitude(hsr, bvec)

Get the index of the basis state that overlaps with bvec, and the value of the overlap.
Currentiy it is guaranteed to be at most one.
Returns (i, ⟨b|ϕᵢ⟩). For the unsymmetrized `HilbertSpaceRepresentation`, the amplitude is
1 of Int type.
If no such basis vector exists, return (-1, 0).
"""
function get_basis_index_amplitude(hsr::HilbertSpaceRepresentation, bvec::Unsigned)
    index = findindex(hsr.basis, bvec)
    return (index=index, amplitude=(index <= 0) ? 0 : 1)
end


"""
    represent(hs, binary_type=UInt, basis_type=SortedIndexedVector)
    represent(hs, allowed_quantum_numbers, binary_type=UInt, basis_type=SortedIndexedVector)

Make a HilbertSpaceRepresentation with all the basis vectors of the specified HilbertSpace,
or, with `allowed_quantum_numbers`, with the basis vectors whose quantum number is one of them.
`allowed_quantum_numbers` is a vector of quantum number tuples; when the Hilbert space has
a single quantum number, a vector of integers is also accepted.

The basis vectors are stored as `binary_type`, in a `basis_type`, which is either
[`SortedIndexedVector`](@ref) (binary search) or [`DictIndexedVector`](@ref) (hash table).
`binary_type` needs at least one more bit than the Hilbert space; an `ArgumentError` is thrown otherwise.
"""
function represent(
    hs::AbstractHilbertSpace,
    ::Type{BR}=UInt,
    ::Type{BT}=SortedIndexedVector
) where {BR<:Unsigned, BT<:AbstractIndexedVector}
    basis_list = hs_get_basis_list(hs, BR)
    basis = BT(basis_list)
    return HilbertSpaceRepresentation(basespace(hs), basis)
end


function represent(
    hs::AbstractHilbertSpace{QN},
    allowed_quantum_numbers::AbstractVector{QN},
    ::Type{BR}=UInt,
    ::Type{BT}=SortedIndexedVector
) where {QN, BR, BT}
    basis_list = hs_get_basis_list(hs, allowed_quantum_numbers, BR)
    basis = BT(basis_list)
    return HilbertSpaceRepresentation(basespace(hs), basis)
end


function represent(
    hs::AbstractHilbertSpace{Tuple{I}},
    allowed_quantum_numbers::AbstractVector{I},
    ::Type{BR}=UInt,
    ::Type{BT}=SortedIndexedVector
) where {I<:AbstractQuantumNumber, BR, BT}
    return represent(hs, [(x,) for x in allowed_quantum_numbers], BR, BT)
end


"""
    represent(hs, basis_list, basis_type=SortedIndexedVector)

Make a HilbertSpaceRepresentation with the provided list of basis vectors,
a vector of unsigned integers, stored in a `basis_type`.
With the default [`SortedIndexedVector`](@ref), `basis_list` must be sorted.
"""
function represent(
    hs::AbstractHilbertSpace,
    basis_list::AbstractVector{BR},
    ::Type{BT}=SortedIndexedVector
) where {BR<:Unsigned, BT<:AbstractIndexedVector}
    basis = BT(basis_list)
    return HilbertSpaceRepresentation(basespace(hs), basis)
end

# With a single unsigned quantum number, a vector of unsigned integers is read as a basis
# list. Pass the quantum numbers as one-tuples to select sectors instead.
function represent(
    hs::AbstractHilbertSpace{Tuple{I}},
    basis_list::AbstractVector{I},
    ::Type{BT}=SortedIndexedVector
) where {I<:Unsigned, BT<:AbstractIndexedVector}
    return HilbertSpaceRepresentation(basespace(hs), BT(basis_list))
end


# COV_EXCL_START

"""
    represent_array(hs, binary_type=UInt)

Make a HilbertSpaceRepresentation with all the basis vectors of the specified HilbertSpace
using `SortedIndexedVector`.

Deprecated: use `represent(hs, binary_type, SortedIndexedVector)`.
"""
function represent_array(hs::AbstractHilbertSpace, ::Type{BR}=UInt) where {BR<:Unsigned}
    @warn "represent_array deprecated. Use represent(hs, BR, BT) instead." maxlog=1
    basis_list = hs_get_basis_list(hs, BR)
    basis = SortedIndexedVector(basis_list)
    return HilbertSpaceRepresentation(basespace(hs), basis)
end


"""
    represent_array(hs, basis_list)

Make a HilbertSpaceRepresentation with the provided list of basis vectors
using `SortedIndexedVector`.

Deprecated: use `represent(hs, basis_list, SortedIndexedVector)`.
"""
function represent_array(hs::AbstractHilbertSpace, basis_list::AbstractVector{BR}) where {BR<:Unsigned}
    @warn "represent_array deprecated. Use represent(hs, BR, BT) instead." maxlog=1
    basis = SortedIndexedVector(basis_list)
    return HilbertSpaceRepresentation(basespace(hs), basis)
end


"""
    represent_dict(hs, binary_type=UInt)

Make a HilbertSpaceRepresentation with all the basis vectors of the specified HilbertSpace
using `Dict{binary_type, Int}`.

Deprecated: use `represent(hs, binary_type, DictIndexedVector)`.
"""
function represent_dict(hs::AbstractHilbertSpace, ::Type{BR}=UInt) where {BR<:Unsigned}
    @warn "represent_dict deprecated. Use represent(hs, BR, BT) instead." maxlog=1
    basis_list = hs_get_basis_list(hs, BR)
    basis = DictIndexedVector(basis_list)
    return HilbertSpaceRepresentation(basespace(hs), basis)
end


"""
    represent_dict(hs, basis_list)

Make a HilbertSpaceRepresentation with the provided list of basis vectors using `Dict`.

Deprecated: use `represent(hs, basis_list, DictIndexedVector)`.
"""
function represent_dict(hs::AbstractHilbertSpace, basis_list::AbstractVector{BR}) where {BR<:Unsigned}
    @warn "represent_dict deprecated. Use represent(hs, BR, BT) instead." maxlog=1
    basis = DictIndexedVector(basis_list)
    return HilbertSpaceRepresentation(basespace(hs), basis)
end

# COV_EXCL_STOP
