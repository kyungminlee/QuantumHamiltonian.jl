using SparseArrays
using LinearAlgebra
using QuantumHamiltonian
using LatticeTools
using MinimalPerfectHash

n_sites = 7;
(hs, σ) = QuantumHamiltonian.Toolkit.spin_half_system(n_sites)

unitcell = makeunitcell(1.0; SiteType=String)
addsite!(unitcell, "Spin", FractCoord([0], [0.0]))
lattice = make_lattice(unitcell, n_sites)
tsym = FiniteTranslationSymmetry(lattice)
tsymbed = embed(lattice, tsym)

Sx = sum(σ(i,:x) for i in 1:n_sites)
Sy = sum(σ(i,:y) for i in 1:n_sites)
Sz = sum(σ(i,:z) for i in 1:n_sites)

spin_squared = simplify( Sx^2 + Sy^2 + Sz^2 )
j1 = sum(σ(i, j) * σ(mod(i, n_sites)+1 , j) for i in 1:n_sites for j in [:x, :y, :z]);
@show j1

for qn in quantum_number_sectors(hs)
    hsr = represent(hs, [qn], UInt, DictIndexedVector);

    let j1_rep = represent(represent(hs), j1)
        @show eigvals(Hermitian(Matrix(j1_rep)))
    end

    let
        rhsr = symmetry_reduce_serial(hsr, IrrepComponent(tsymbed, 2))
        @show tsym.orthogonal_coordinates[2]
        j1_redrep = represent(rhsr, j1)
        m =  Matrix(j1_redrep)
        println("m = ")
        display(m)
end
end # for qn

# All momentum sectors of the 2Sz = 1 sector
hsr = represent(hs, [1], UInt, DictIndexedVector);

for tsym_irrep_index in 1:num_irreps(tsym)
    rhsr = symmetry_reduce_serial(hsr, IrrepComponent(tsymbed, tsym_irrep_index))
    j1_redrep = represent(rhsr, j1)
    m =  Matrix(j1_redrep)
    @show eigvals(Hermitian(m))
end

psym = project(PointSymmetryDatabase.get(2), [1 0 0;])  # inversion symmetry

@show psym.hermann_mauguin

@show iscompatible(tsym, psym)
for tsym_irrep_index in 1:num_irreps(tsym)
    psym_little = little_symmetry(tsym, tsym_irrep_index, psym)
    @assert iscompatible(tsym, tsym_irrep_index, psym_little)
    @show psym_little.hermann_mauguin


end
