export transition_matrix

import SparseArrays

# The bit-string basis states underlying a representation, each with the
# index of the basis vector of the representation it belongs to and its
# amplitude in it: |ϕᵢ⟩ = Σ_b amplitude(b) |b⟩ over the b with index i.
_bit_basis(hsr::HilbertSpaceRepresentation) = hsr.basis
_bit_basis(rhsr::ReducedHilbertSpaceRepresentation) = _bit_basis(rhsr.parent)


"""
    transition_matrix(row, col, op; tol=√eps)

Sparse matrix of `op` from the space of the representation `col` to that of
`row`, with elements `⟨ϕᵢ(row)| op |ϕⱼ(col)⟩`. The two representations may
differ: two quantum number sectors (for an operator that changes the
quantum number, such as a creation operator or S⁺), or two
symmetry-reduced representations with different irreducible representations
(for an operator that carries momentum). Components of `op|ϕⱼ⟩` outside the
space of `row` are dropped.

Every basis vector is expanded in bit-string states, so, unlike
`represent(rhsr, op)`, `op` need not commute with the symmetry. With
`row == col` and a symmetric `op` the result equals
`sparse(represent(col, op))`.

Both representations must be built on Hilbert spaces with the same bit
layout, and their basis vectors must be normalized, as those made by
`represent` and `symmetry_reduce` are.
"""
function transition_matrix(
    row::Union{HilbertSpaceRepresentation, ReducedHilbertSpaceRepresentation},
    col::Union{HilbertSpaceRepresentation, ReducedHilbertSpaceRepresentation},
    op::AbstractOperator;
    tol::Real=sqrt(eps(Float64)),
)
    if bintype(row) != bintype(col)
        throw(ArgumentError("the two representations use different binary types $(bintype(row)) and $(bintype(col))"))
    end
    S = promote_type(valtype(typeof(op)), scalartype(row), scalartype(col), Int)
    m, n = dimension(row), dimension(col)
    columns = [Dict{Int, S}() for _ in 1:n]
    for bcol in _bit_basis(col)
        (icol, ampl_col) = get_basis_index_amplitude(col, bcol)
        (icol > 0 && !iszero(ampl_col)) || continue
        column = columns[icol]
        for (brow, ampl) in get_column_iterator(op, bcol)
            (irow, ampl_row) = get_basis_index_amplitude(row, brow)
            irow > 0 || continue
            column[irow] = get(column, irow, zero(S)) + conj(ampl_row) * ampl * ampl_col
        end
    end
    colptr = ones(Int, n+1)
    rowval = Int[]
    nzval = S[]
    for icol in 1:n
        column = columns[icol]
        for irow in sort!(collect(keys(column)))
            v = column[irow]
            abs(v) > tol || continue
            push!(rowval, irow)
            push!(nzval, v)
        end
        colptr[icol+1] = length(rowval) + 1
    end
    return SparseArrays.SparseMatrixCSC{S, Int}(m, n, colptr, rowval, nzval)
end
