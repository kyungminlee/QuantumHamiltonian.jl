# Deprecated names. Each forwards to `represent` with an explicit basis type.

@deprecate represent_array(hs::AbstractHilbertSpace) represent(hs, UInt, SortedIndexedVector)
@deprecate represent_array(hs::AbstractHilbertSpace, binary_type::Type{<:Unsigned}) represent(hs, binary_type, SortedIndexedVector)
@deprecate represent_array(hs::AbstractHilbertSpace, basis_list::AbstractVector{<:Unsigned}) represent(hs, basis_list, SortedIndexedVector)
@deprecate represent_dict(hs::AbstractHilbertSpace) represent(hs, UInt, DictIndexedVector)
@deprecate represent_dict(hs::AbstractHilbertSpace, binary_type::Type{<:Unsigned}) represent(hs, binary_type, DictIndexedVector)
@deprecate represent_dict(hs::AbstractHilbertSpace, basis_list::AbstractVector{<:Unsigned}) represent(hs, basis_list, DictIndexedVector)

@doc """
    represent_array(hs, binary_type=UInt)
    represent_array(hs, basis_list)

Deprecated: use [`represent`](@ref)`(hs, binary_type, SortedIndexedVector)` or
`represent(hs, basis_list, SortedIndexedVector)`.
""" represent_array

@doc """
    represent_dict(hs, binary_type=UInt)
    represent_dict(hs, basis_list)

Deprecated: use [`represent`](@ref)`(hs, binary_type, DictIndexedVector)` or
`represent(hs, basis_list, DictIndexedVector)`.
""" represent_dict
