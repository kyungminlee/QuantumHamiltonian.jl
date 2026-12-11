# Representation

## HilbertSpaceRepresentation

A [`HilbertSpaceRepresentation`](@ref) is a representation of the Hilbert space,
with the list of basis vectors in a ascending order of their binary representations, and a lookup table for them.
The [`HilbertSpaceRepresentation`](@ref) is constructed using `represent`,
whose last argument selects the lookup table: [`SortedIndexedVector`](@ref) (the default),
which uses a binary search, or [`DictIndexedVector`](@ref), which uses a `Dict`.
[`represent_array`](@ref) and [`represent_dict`](@ref) are deprecated names for the two choices.

```@docs
represent(::HilbertSpace)
represent_array(::HilbertSpace)
represent_dict(::HilbertSpace)
```
You can also explicitly supply a list of basis vectors
```@docs
represent(::HilbertSpace,::Vector{UInt})
represent_array(::HilbertSpace,::Vector{UInt})
represent_dict(::HilbertSpace,::Vector{UInt})
```

## OperatorRepresentation

An [`OperatorRepresentation`](@ref) is a representation of an operator in the given
Hilbert space representation.
It is an `AbstractMatrix` whose elements are computed on demand: it can be multiplied
with vectors and matrices (`*`, and `mul!` with three or five arguments) without being stored,
or converted to a stored matrix with `sparse` or `Matrix`.

```@docs
represent(::HilbertSpaceRepresentation,::AbstractOperator)
```
