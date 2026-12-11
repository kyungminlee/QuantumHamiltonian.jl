# Symmetry

## ReducedHilbertSpaceRepresentation

## ReducedOperatorRepresentation

## Twisted boundary condition

With a twisted boundary condition, a particle which goes around the lattice along the
`i`th direction picks up the phase `cis(2π * twist[i])`. In the uniform gauge the boundary
condition is periodic, and every term which moves a particle by the displacement `d`
(the difference of the positions of the two sites, in units of the lattice vectors) has its
amplitude multiplied by `cis(-2π κ⋅d)`, where `κ = twist_momentum(lattice, twist)`
(a function of LatticeTools). The translations remain symmetries.

A point operation `M` maps `κ` to `M⁻ᵀ κ`, and is not a symmetry by itself unless the two
are the same. When they differ by a momentum `q` of the finite lattice, the site
permutation followed by the gauge transformation of the momentum `q` is a symmetry:
[`twisted_point_operations`](@ref) returns these operations.
They map the sector of the momentum `k` to that of `M⁻ᵀ k + N q`, where `N` is the total
charge, so the little group of a momentum sector depends on the total charge
([`twisted_little_group_elements`](@ref)), and [`twisted_irrep_iterator`](@ref) returns the
operations and the amplitudes of a sector to be passed to [`symmetry_reduce`](@ref).

The following example is the spin-1/2 XXZ chain of six sites with the twist 1/2, where the
up spins are the particles.

```@example twisted
using LinearAlgebra
using LatticeTools
using QuantumHamiltonian

unitcell = makeunitcell(1.0; SiteType=String)
addsite!(unitcell, "S", FractCoord([0], [0//1]))
lattice = makelattice(unitcell, 6)
tsym = FiniteTranslationSymmetry(lattice)
psym = project(PointSymmetryDatabase.find("-1"), [1 0 0;])
tsymbed = embed(lattice, tsym)
psymbed = embed(lattice, psym)

twist = [1//2]
κ = twist_momentum(lattice, twist)

hs, σ = QuantumHamiltonian.Toolkit.spin_half_system(6)
H = simplify(sum(
    0.5 * (cis(-2π * κ[1]) * σ(mod1(i+1, 6), :+) * σ(i, :-) + cis(2π * κ[1]) * σ(i, :+) * σ(mod1(i+1, 6), :-))
    + 0.3 * σ(i, :z) * σ(mod1(i+1, 6), :z)
    for i in 1:6
))

charge(qn) = (qn[1] + 1) ÷ 2    # 1 for up (2Sz = 1), 0 for down (2Sz = -1)

inversion = elements(psymbed)[2]
twisted_inversion = twisted_point_operations(hs, psymbed, twist; charge=charge)[2]
isinvariant(hs, inversion, H), isinvariant(hs, twisted_inversion, H)
```

The sectors of the two up spins (`2Sz = -2`). The inversion is in the little group of the
momenta `k` with `2(k + Nκ)` integer, which are 1/3 and 5/6:

```@example twisted
N = 2
hsr = represent(hs, [(-2,)])
for tsic in get_irrep_components(tsymbed)
    little = twisted_little_group_elements(tsymbed, tsic.irrep_index, psymbed, twist, N)
    lpsymbed = embed(lattice, little_symmetry(tsym, psym, little))
    for psic in get_irrep_components(lpsymbed)
        pairs = twisted_irrep_iterator(hs, tsic, psic, twist; charge=charge, total_charge=N)
        rhsr = symmetry_reduce(hsr, first.(pairs), last.(pairs))
        println("momentum ", tsym.fractional_momenta[tsic.irrep_index],
                ", little group of order ", length(little),
                ", irrep ", psic.irrep_index, ": dimension ", dimension(rhsr))
    end
end
```

A few things to keep in mind:

- The charges of the local states are integers, and a sector is reduced at a fixed total
  charge.
- The phases are kept exact, so the twist has to be integer or rational, and the
  coordinates of the sites given as floating point numbers are rationalized.
- The Hamiltonian has to be in the uniform gauge with the displacements between the
  positions of the sites, including their positions within the unit cell.
- [`symmetry_reduce`](@ref) takes one dimensional irreps of the little point group. For the
  others, the operations and the amplitudes can be passed to [`symmetry_projection`](@ref).
