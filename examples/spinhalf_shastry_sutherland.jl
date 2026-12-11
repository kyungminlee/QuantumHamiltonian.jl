# Spin-1/2 Heisenberg model on the Shastry-Sutherland lattice, reduced by its space group.
#
# The space group of the lattice, p4gm, is nonsymmorphic: it has glide planes, and no
# point has the full point group 4mm as its site symmetry. `SpaceSymmetry` of LatticeTools
# handles such groups, and its irrep components reduce the Hilbert space in the same way
# as those of the translation, point and symmorphic symmetries.
#
#   H = J' Σ_{dimers} S_i·S_j + J Σ_{nearest neighbours} S_i·S_j
#
# For small J/J', the ground state is the product of singlets on the dimers, with energy
# -3/4 J' per dimer.

using LinearAlgebra
using LatticeTools
using QuantumHamiltonian

# ## Lattice

x = 0.2
unitcell = make_unitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
addsite!(unitcell, "A", FractCoord([x, x + 0.5]))
addsite!(unitcell, "B", FractCoord([1 - x, 0.5 - x]))
addsite!(unitcell, "C", FractCoord([0.5 - x, x]))
addsite!(unitcell, "D", FractCoord([x + 0.5, 1 - x]))
lattice = make_lattice(unitcell, [2 0; 0 2])
n_sites = numsites(lattice.supercell)

# pairs of sites at a given distance, with periodic boundary conditions
function bonds_at(lattice::Lattice, distance::Real; tol=1E-6)
    supercell = lattice.supercell
    coords = [fract2carte(supercell, getsitecoord(supercell, i)) for i in 1:numsites(supercell)]
    out = Tuple{Int, Int}[]
    for i in eachindex(coords), j in (i+1):length(coords), n1 in -1:1, n2 in -1:1
        R = supercell.latticevectors * [n1, n2]
        if isapprox(norm(coords[j] + R - coords[i]), distance; atol=tol)
            push!(out, (i, j))
        end
    end
    return out
end

neighbour_bonds = bonds_at(lattice, norm([0.5, 2x - 0.5]))            # four for each site
dimer_bonds = bonds_at(lattice, norm([1 - 2x, 1 - 2x]))               # one for each site
println("sites: ", n_sites, ", nearest-neighbour bonds: ", length(neighbour_bonds), ", dimers: ", length(dimer_bonds))

# ## Hamiltonian

J, Jp = 0.5, 1.0
(hs, σ) = QuantumHamiltonian.Toolkit.spin_half_system(n_sites)
heisenberg(i, j) = 0.25 * (σ(i, :x) * σ(j, :x) + σ(i, :y) * σ(j, :y) + σ(i, :z) * σ(j, :z))
hamiltonian = simplify(
    sum(Jp * heisenberg(i, j) for (i, j) in dimer_bonds)
    + sum(J * heisenberg(i, j) for (i, j) in neighbour_bonds)
)

# ## Space group

tsym = FiniteTranslationSymmetry(lattice)
rotation = PointOperation([0 -1; 1 0])                     # fourfold axis at the origin
glide = SpaceOperation([-1 0; 0 1], [1//2, 1//2])          # (x, y) -> (-x + 1/2, y + 1/2)
ssym = SpaceSymmetry(tsym, [rotation, glide])
ssymbed = embed(lattice, ssym)
println("space group of order ", group_order(ssym), ", symmorphic: ", issymmorphic(ssym))
println("the Hamiltonian is invariant: ", isinvariant(hs, ssymbed, hamiltonian))
println()

# ## Diagonalization in each sector

hsr = represent(hs, [(0,)])                                 # Sz = 0
println("dimension of the Sz = 0 sector: ", dimension(hsr))
println()
println("momentum      irrep  dim  row   sector dimension   lowest energy")

ground_state_energy = Inf
total_dimension = 0
irrep_index = Dict{Int, Dict{Any, Int}}()
for ssic in get_irrep_components(ssymbed)
    rhsr = symmetry_reduce(hsr, ssic)
    global total_dimension += dimension(rhsr)
    k = fractional_momentum(ssic)
    # label the irreps of the little group at each momentum in the order of appearance
    irreps_here = get!(irrep_index, ssic.irrep.momentum_index, Dict{Any, Int}())
    index = get!(irreps_here, ssic.irrep.characters, length(irreps_here) + 1)
    lowest = if dimension(rhsr) > 0
        e = minimum(eigvals(Hermitian(Matrix(represent(rhsr, hamiltonian)))))
        global ground_state_energy = min(ground_state_energy, e)
        string(round(e; digits=8))
    else
        "-"
    end
    println(
        rpad(join(string.(k), ", "), 14), rpad(index, 7), rpad(irrep_dimension(ssic.irrep), 5),
        rpad(ssic.irrep_component, 6), rpad(dimension(rhsr), 19), lowest,
    )
end
println()
println("sum of the sector dimensions: ", total_dimension)
println("ground state energy         : ", ground_state_energy)
println("energy of the dimer singlets: ", -0.75 * Jp * length(dimer_bonds))
