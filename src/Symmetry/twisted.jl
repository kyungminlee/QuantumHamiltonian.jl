export gauge_transformation
export twisted_point_operations
export twisted_little_group_elements
export twisted_irrep_iterator

import LinearAlgebra
using GroupTools
using LatticeTools


_exact_number(x::Union{Integer, Rational}) = Rational{Int}(x)
_exact_number(x::AbstractFloat) = rationalize(Int, x)

function _exact_vector(v::AbstractVector{<:Real}, what::AbstractString)
    if !(eltype(v) <: Union{Integer, Rational})
        throw(ArgumentError("$what should be integer or rational (got $(eltype(v)))"))
    end
    return Vector{Rational{Int}}(v)
end

# Positions of the sites of the lattice in units of the lattice vectors of the unit cell
# (not of the supercell), in the order of the sites of the supercell.
function _site_positions(lattice::Lattice)
    unitcell = lattice.unitcell
    supercell = lattice.supercell
    return map(1:numsites(supercell)) do i
        (sitename, R) = getsitename(supercell, i)
        fc = getsitecoord(unitcell, sitename)
        Vector{Rational{Int}}(R + fc.whole) + _exact_number.(fc.fraction)
    end
end

function _integer_charge(charge, site::Site, state_index::Integer)
    c = charge(get_quantum_number(site, state_index))
    if !(c isa Real && isinteger(c))
        throw(ArgumentError("charge of a local state should be an integer (got $(repr(c)))"))
    end
    return Int(c)
end

# q = M⁻ᵀ κ - κ, where κ is the momentum of the twist
function _twist_gauge_momentum(kappa::AbstractVector{<:Rational}, matrix::AbstractMatrix{<:Integer})
    return transpose(inv(Rational{Int}.(matrix))) * kappa - kappa
end

# whether q is a momentum of the finite lattice: q ⋅ Aᵢ integer for every vector Aᵢ of the supercell
function _iscluster_momentum(shape::AbstractMatrix{<:Integer}, q::AbstractVector{<:Rational})
    return all(isinteger, transpose(shape) * q)
end


"""
    gauge_transformation(hilbert_space, positions, momentum; charge)
    gauge_transformation(hilbert_space, lattice, momentum; charge)

Return the gauge transformation which multiplies a basis state by

```math
\\exp \\Big( 2 \\pi i \\, q \\cdot \\sum_j r_j c_j \\Big)
```

as a [`LocalGeneralizedPermutation`](@ref), where `q` is `momentum` (in units of the
reciprocal lattice vectors), `r_j` is the position of site `j` (`positions[j]`, in units of
the lattice vectors), and `c_j` is the charge of the local state of site `j`.

`charge` is a function which takes the quantum number of a local state (a tuple) and returns
its charge, which has to be an integer: the number of particles whose hopping amplitudes
carry the phase of the twist. For a spin-1/2 system with the quantum number `2 Sz = ±1`, for
example, `charge = qn -> (qn[1] + 1) ÷ 2`.

With a `Lattice` of LatticeTools, the positions are those of its sites (the coordinates of
the unit cell plus the cell), in the order of the sites of the supercell. The phases are kept
exact, so `momentum` should be integer or rational; coordinates given as floating point
numbers are rationalized.
"""
function gauge_transformation(
    hs::HilbertSpace,
    positions::AbstractVector{<:AbstractVector{<:Real}},
    momentum::AbstractVector{<:Real};
    charge
)
    if length(positions) != length(hs.sites)
        throw(ArgumentError("number of positions ($(length(positions))) should be the number of sites ($(length(hs.sites)))"))
    end
    q = _exact_vector(momentum, "momentum")
    operations = map(enumerate(hs.sites)) do (i, site)
        r = _exact_number.(positions[i])
        if length(r) != length(q)
            throw(DimensionMismatch("position of site $i and momentum should have the same dimension"))
        end
        θ = LinearAlgebra.dot(q, r)
        phases = [Phase(θ * _integer_charge(charge, site, s)) for s in 1:dimension(site)]
        GeneralizedPermutation(collect(1:dimension(site)), phases)
    end
    return LocalGeneralizedPermutation(operations)
end

function gauge_transformation(hs::HilbertSpace, lattice::Lattice, momentum::AbstractVector{<:Real}; charge)
    return gauge_transformation(hs, _site_positions(lattice), momentum; charge=charge)
end


"""
    twisted_point_operations(hilbert_space, psymbed, twist; charge)

Return the operations which take the place of the point operations of `psymbed` (a
`SymmetryEmbedding` of a `PointSymmetry`) with the twisted boundary condition `twist`, in
the order of the elements of `psymbed`.

The Hamiltonian is assumed to be in the uniform gauge (see `twist_momentum` of LatticeTools):
the boundary condition is periodic, and every term which moves a particle by the
displacement `d` has its amplitude multiplied by `cis(-2π κ⋅d)`, where
`κ = twist_momentum(lattice, twist)` and `d` is the difference of the positions of the two
sites in units of the lattice vectors, including the positions of the sites within the
unit cell.

A point operation `M` maps `κ` to `M⁻ᵀ κ`, so by itself it is a symmetry only if it leaves
`κ` invariant. If it leaves `κ` invariant up to a momentum of the finite lattice,
`q = M⁻ᵀ κ - κ`, then the site permutation of `M` followed by the gauge transformation of
the momentum `q` ([`gauge_transformation`](@ref)) is a symmetry. Each element returned is
this product, a `ProductOperation` of a [`LocalGeneralizedPermutation`](@ref) and a
`SitePermutation`, and they multiply as the point operations do.
An `ArgumentError` is thrown if `q` is not a momentum of the finite lattice for some element;
use the subgroup of the elements for which it is (`little_symmetry(tsym, psym, elements)` of
LatticeTools; see [`twisted_little_group_elements`](@ref)).

`twist` should be integer or rational. See [`gauge_transformation`](@ref) for `charge`.

A translation `a` does not commute with these operations at a fixed total charge `N`, but
maps the sector of the momentum `k` to that of `M⁻ᵀ k + N q`:
see [`twisted_little_group_elements`](@ref) and [`twisted_irrep_iterator`](@ref).
"""
function twisted_point_operations(
    hs::HilbertSpace,
    psymbed::SymmetryEmbedding{PointSymmetry},
    twist::AbstractVector{<:Real};
    charge
)
    lattice = psymbed.lattice
    kappa = twist_momentum(lattice, _exact_vector(twist, "twist"))
    positions = _site_positions(lattice)
    shape = lattice.hypercube.shape_matrix
    return map(zip(psymbed.symmetry.matrix_representations, elements(psymbed))) do (matrix, permutation)
        q = _twist_gauge_momentum(kappa, matrix)
        if !_iscluster_momentum(shape, q)
            throw(ArgumentError(
                "point operation with matrix $matrix maps the twist to a twist which differs by $q, " *
                "which is not a momentum of the finite lattice"
            ))
        end
        ProductOperation(gauge_transformation(hs, positions, q; charge=charge), permutation)
    end
end


"""
    twisted_little_group_elements(tsym, tsym_irrep_index, psym, twist, total_charge)

Return the indices of the elements of the point symmetry `psym` which, with the twisted
boundary condition `twist` and the total charge `total_charge`, are symmetries of the sector
of the irrep `tsym_irrep_index` of the translation symmetry `tsym`. `tsym` and `psym` can be
both symmetries or both embeddings.

With `κ = twist_momentum(tsym, twist)` and `q = M⁻ᵀ κ - κ`, the element `M` is in the little
group if `q` is a momentum of the finite lattice, and `M⁻ᵀ k + N q` is `k` up to a reciprocal
lattice vector, where `k` is the momentum of the irrep and `N` the total charge. In other
words, `M` leaves the crystal momentum `k + N κ` invariant.

The elements form a subgroup; `little_symmetry(tsym, psym, elements)` of LatticeTools is its
point symmetry, whose irrep components are used by [`twisted_irrep_iterator`](@ref).
"""
function twisted_little_group_elements(
    tsym::FiniteTranslationSymmetry,
    tsym_irrep_index::Integer,
    psym::PointSymmetry,
    twist::AbstractVector{<:Real},
    total_charge::Integer
)
    kappa = twist_momentum(tsym, _exact_vector(twist, "twist"))
    shape = tsym.hypercube.shape_matrix
    k = tsym.fractional_momenta[tsym_irrep_index]
    return [
        i for (i, matrix) in enumerate(psym.matrix_representations)
        if _istwisted_little(shape, kappa, k, matrix, total_charge)
    ]
end

function twisted_little_group_elements(
    tsymbed::SymmetryEmbedding{FiniteTranslationSymmetry},
    tsym_irrep_index::Integer,
    psymbed::SymmetryEmbedding{PointSymmetry},
    twist::AbstractVector{<:Real},
    total_charge::Integer
)
    return twisted_little_group_elements(tsymbed.symmetry, tsym_irrep_index, psymbed.symmetry, twist, total_charge)
end

function _istwisted_little(shape, kappa, k, matrix, total_charge::Integer)
    q = _twist_gauge_momentum(kappa, matrix)
    _iscluster_momentum(shape, q) || return false
    k2 = transpose(inv(Rational{Int}.(matrix))) * k + total_charge * q
    return all(isinteger, k2 - k)
end


"""
    twisted_irrep_iterator(hilbert_space, tsic, psic, twist; charge, total_charge)

Return the pairs `(operation, amplitude)` of the sector, with the twisted boundary condition
`twist`, given by the irrep component `tsic` of the embedded translation symmetry and the
irrep component `psic` of an embedded point symmetry. The operations are the products of the
translations and of the [`twisted_point_operations`](@ref) (a `ProductOperation` of a
`SitePermutation`, a [`LocalGeneralizedPermutation`](@ref) and a `SitePermutation`), and the
amplitudes are the products of the amplitudes of the two irrep components.

Every element of the point symmetry has to be in the little group of the sector
([`twisted_little_group_elements`](@ref)), which depends on the total charge, so the Hilbert
space representation to be reduced has to be that of the sector of the total charge
`total_charge` (an integer). An `ArgumentError` is thrown otherwise.

If the irrep of `psic` is one dimensional, the operations and the amplitudes can be passed
to [`symmetry_reduce`](@ref); if not, to [`symmetry_projection`](@ref).

```julia
elements = twisted_little_group_elements(tsymbed, tsic.irrep_index, psymbed, twist, N)
lpsymbed = embed(lattice, little_symmetry(tsym, psym, elements))
for psic in get_irrep_components(lpsymbed)
    pairs = twisted_irrep_iterator(hs, tsic, psic, twist; charge=charge, total_charge=N)
    rhsr = symmetry_reduce(hsr, first.(pairs), last.(pairs))
end
```
"""
function twisted_irrep_iterator(
    hs::HilbertSpace,
    tsic::IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}},
    psic::IrrepComponent{SymmetryEmbedding{PointSymmetry}},
    twist::AbstractVector{<:Real};
    charge,
    total_charge::Integer
)
    tsymbed = tsic.symmetry
    psymbed = psic.symmetry
    tsym = tsymbed.symmetry
    kappa = twist_momentum(tsym, _exact_vector(twist, "twist"))
    shape = tsym.hypercube.shape_matrix
    k = tsym.fractional_momenta[tsic.irrep_index]
    for matrix in psymbed.symmetry.matrix_representations
        if !_istwisted_little(shape, kappa, k, matrix, total_charge)
            throw(ArgumentError(
                "point operation with matrix $matrix is not in the little group of the momentum $k " *
                "with the twist $twist and the total charge $total_charge"
            ))
        end
    end
    point_operations = twisted_point_operations(hs, psymbed, twist; charge=charge)
    point_amplitudes = [a for (_, a) in get_irrep_iterator(psic)]
    translations = collect(get_irrep_iterator(tsic))
    return [
        (ProductOperation(t, p.operations...), ta * pa)
        for (p, pa) in zip(point_operations, point_amplitudes)
        for (t, ta) in translations
    ]
end
