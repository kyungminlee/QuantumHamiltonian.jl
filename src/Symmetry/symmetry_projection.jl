export symmetry_projection

import SparseArrays


"""
    symmetry_projection(hsr, irrep_component; tol=√ϵ)
    symmetry_projection(hsr, symops, amplitudes; tol=√ϵ)

Return a sparse matrix `V` whose columns are an orthonormal basis, in the basis of the
Hilbert space representation `hsr`, of the sector given by `irrep_component`
(an `AbstractSymmetryIrrepComponent` of LatticeTools), or by the symmetry operations
`symops` and their `amplitudes`. The sector is the range of the projector

```math
P = \\frac{\\sum_g a_g^* U(g)}{\\sum_g |a_g|^2}
```

where `U(g)` is the action of the operation `g` on the Hilbert space and `a_g` is its
amplitude. For the component `i` of an irreducible representation `D`, the amplitudes
given by `get_irrep_iterator` are the diagonal elements `D_{ii}(g)`.

Unlike [`symmetry_reduce`](@ref), the amplitudes need not have norm 1 or 0, so this works
for every irrep component, including those of the irreps of a space group which are not
monomial (see `ismonomial` of LatticeTools). The price is that a basis vector of the
sector is a general combination of the basis states of an orbit, so the sector is given
as a matrix and not as a [`ReducedHilbertSpaceRepresentation`](@ref).

An operator `op` which is invariant under the operations (see [`isinvariant`](@ref)) is
block diagonal, and its block in the sector is

```julia
V = symmetry_projection(hsr, irrep_component)
H = V' * sparse(represent(hsr, op)) * V
```

The basis is built orbit by orbit: every column of `V` is supported on the orbit of one
basis state under the operations. Within an orbit the choice of the orthonormal basis is
arbitrary, but deterministic. An `ArgumentError` is thrown if `hsr` is not closed under
the operations, or if `P` is not an orthogonal projector within `tol`.
"""
function symmetry_projection(
    hsr::AbstractHilbertSpaceRepresentation,
    psic::AbstractSymmetryIrrepComponent;
    tol::Real=Base.rtoldefault(Float64)
)
    symops_and_amplitudes = collect(get_irrep_iterator(psic))
    symops = [x for (x, y) in symops_and_amplitudes]
    amplitudes = [y for (x, y) in symops_and_amplitudes]
    return symmetry_projection(hsr, symops, amplitudes; tol=tol)
end


function symmetry_projection(
    hsr::AbstractHilbertSpaceRepresentation{BR, C},
    symops::AbstractArray{OperationType},
    amplitudes::AbstractArray{InputScalarType};
    tol::Real=Base.rtoldefault(Float64)
) where {BR, C, OperationType<:AbstractSymmetryOperation, InputScalarType<:Number}
    if hsr isa ReducedHilbertSpaceRepresentation
        throw(ArgumentError("symmetry projection of a ReducedHilbertSpaceRepresentation is not supported; project the unreduced representation instead"))
    end
    if length(symops) != length(amplitudes)
        throw(ArgumentError("number of symmetry operations and number of amplitudes should match ($(length(symops)) != $(length(amplitudes)))"))
    elseif length(symops) < 1
        throw(ArgumentError("length of symops cannot be less than 1"))
    end
    weight = sum(abs2, amplitudes)
    if !(weight > tol)
        throw(ArgumentError("amplitudes cannot all be zero"))
    end
    coefficients = ComplexF64[conj(a) / weight for a in amplitudes]
    active = [i for (i, c) in enumerate(coefficients) if abs(c) * weight > tol]

    n_basis = dimension(hsr)
    visited = falses(n_basis)
    position = zeros(Int, n_basis)  # position of a basis state within the current orbit

    rows = Int[]
    cols = Int[]
    vals = ComplexF64[]
    n_columns = 0

    orbit = Int[]
    images = Tuple{Int, Int, ComplexF64}[]  # (from, to, coefficient) in indices of hsr

    for ivec in 1:n_basis
        visited[ivec] && continue
        empty!(orbit)
        empty!(images)
        push!(orbit, ivec)
        visited[ivec] = true
        position[ivec] = 1
        cursor = 1
        while cursor <= length(orbit)
            jvec = orbit[cursor]
            cursor += 1
            bvec = get_basis_state(hsr, jvec)
            for i in eachindex(symops)
                bvec_prime, ampl_prime = symmetry_apply(hsr, symops[i], bvec, one(ComplexF64))
                kvec, ampl_k = get_basis_index_amplitude(hsr, bvec_prime)
                if kvec <= 0
                    throw(ArgumentError("the Hilbert space representation is not closed under the symmetry operations"))
                end
                if !visited[kvec]
                    visited[kvec] = true
                    push!(orbit, kvec)
                    position[kvec] = length(orbit)
                end
                push!(images, (jvec, kvec, coefficients[i] * ampl_prime * ampl_k))
            end
        end

        m = length(orbit)
        P = zeros(ComplexF64, m, m)
        for (jvec, kvec, c) in images
            P[position[kvec], position[jvec]] += c
        end
        if !isapprox(P, P'; atol=tol)
            throw(ArgumentError("the operations and amplitudes do not define an orthogonal projector (not Hermitian)"))
        end
        eigenvalues, eigenvectors = LinearAlgebra.eigen(LinearAlgebra.Hermitian((P + P') / 2))
        for (λ, v) in zip(eigenvalues, eachcol(eigenvectors))
            if isapprox(λ, 1; atol=tol)
                n_columns += 1
                # fix the phase: the largest element is real and positive
                pivot = v[argmax(abs.(v))]
                phase = conj(pivot) / abs(pivot)
                for (x, jvec) in zip(v, orbit)
                    abs(x) > tol || continue
                    push!(rows, jvec)
                    push!(cols, n_columns)
                    push!(vals, x * phase)
                end
            elseif !isapprox(λ, 0; atol=tol)
                throw(ArgumentError("the operations and amplitudes do not define an orthogonal projector (eigenvalue $λ)"))
            end
        end
    end
    return SparseArrays.sparse(rows, cols, vals, n_basis, n_columns)
end
