using SparseArrays
using LinearAlgebra
using QuantumHamiltonian
using LatticeTools
using MinimalPerfectHash

@show  Threads.nthreads()

## Set up lattice
n1, n2 = 4, 4
n_sites = n1 * n2;

unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
addsite!(unitcell, "Spin", FractCoord([0, 0], [0.0, 0.0]))
lattice = make_lattice(unitcell, [n1 0; 0 n2])
tsym = FiniteTranslationSymmetry(lattice)
psym = project(PointSymmetryDatabase.get(13), [1 0 0; 0 1 0])  # inversion symmetry
tsymbed = embed(lattice, tsym)
psymbed = embed(lattice, psym)

## Setup Hilbert Space
(hs, σ) = QuantumHamiltonian.Toolkit.spin_half_system(n_sites)

## Setup Operators
Sx = sum(σ(i,:x) for i in 1:n_sites)
Sy = sum(σ(i,:y) for i in 1:n_sites)
Sz = sum(σ(i,:z) for i in 1:n_sites)

spin_squared = simplify( Sx^2 + Sy^2 + Sz^2 )
j1 = NullOperator()
sub2ind(i1::Integer, i2::Integer) = (i1-1)%n1 + ((i2-1)%n2)*n1 + 1
ind2sub(i::Integer) = (mod(i, n1), mod(i ÷ n1, n2))
for i1 in 1:n1, i2 in 1:n2
    global j1
    j1 += sum(σ(sub2ind(i1, i2), μ) * σ(sub2ind(i1+1, i2), μ) for μ in [:x, :y, :z])
    j1 += sum(σ(sub2ind(i1, i2), μ) * σ(sub2ind(i1, i2+1), μ) for μ in [:x, :y, :z])
end
j1 = simplify(j1)


## Full Solution


alleigenvalues1 = nothing

## Using translation symmetry only
println("## Translation Symmetry Only")
if true
    global alleigenvalues1

    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector)
        for tsym_irrep_index in 1:num_irreps(tsym)
            tsic = IrrepComponent(tsymbed, tsym_irrep_index, 1)
            rhssr = symmetry_reduce_serial(hssr, tsic)
            rhssr2 = symmetry_reduce_parallel(hssr, tsic)
            dimension(rhssr) == 0 && continue
            println("- QN: $qn\ttsym: $tsym_irrep_index/$(num_irreps(tsym))\tdimension: $(dimension(rhssr))")
            m = Matrix(represent(rhssr, j1))
            m2 = Matrix(represent(rhssr2, j1))
            append!(alleigenvalues2, eigvals(Hermitian(m)))
            append!(alleigenvalues3, eigvals(Hermitian(m2)))
        end
    end
    sort!(alleigenvalues2)
    sort!(alleigenvalues3)
    alleigenvalues1 = alleigenvalues2

    @show length(alleigenvalues2)
    @show length(alleigenvalues3)
    @show norm(alleigenvalues1 - alleigenvalues2)
    @show norm(alleigenvalues1 - alleigenvalues3)
end


if false
    println("## Point Symmetry Only")
    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector);
        for psym_irrep_index in 1:num_irreps(psym)
            for psym_irrep_compo in 1:irrep_dimension(psym, psym_irrep_index)
                psic = IrrepComponent(psymbed, psym_irrep_index, psym_irrep_compo)
                rhssr = symmetry_reduce_serial(hssr, psic)
                rhssr2 = symmetry_reduce_parallel(hssr, psic)
                dimension(rhssr) == 0 && continue
                println("- QN: $qn\tpsym: $psym_irrep_index/$(num_irreps(psym))\t$psym_irrep_compo/$(irrep_dimension(psym, psym_irrep_index))\tdimension:$(dimension(rhssr))")
                m = Matrix(represent(rhssr, j1))
                m2 = Matrix(represent(rhssr2, j1))
                append!(alleigenvalues2, eigvals(Hermitian(m)))
                append!(alleigenvalues3, eigvals(Hermitian(m2)))
            end
        end
    end
    sort!(alleigenvalues2)
    sort!(alleigenvalues3)

    @show length(alleigenvalues2)
    @show length(alleigenvalues3)
    @show norm(alleigenvalues1 - alleigenvalues2)
    @show norm(alleigenvalues1 - alleigenvalues3)
end


## Use both

println("## Translation AND Point Symmetry")
let
    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector);
        for tsym_irrep_index in 1:num_irreps(tsym)
            tsic = IrrepComponent(tsymbed, tsym_irrep_index, 1)
            psym_little = little_symmetry(tsic, psymbed)
            for psym_irrep_index in 1:num_irreps(psym_little)
                for psym_irrep_compo in 1:irrep_dimension(psym_little, psym_irrep_index)
                    psic = IrrepComponent(psym_little, psym_irrep_index, psym_irrep_compo)
                    ssic = SymmorphicIrrepComponent(tsic, psic)
                    rhssr = symmetry_reduce_serial(hssr, ssic)
                    rhssr2 = symmetry_reduce_parallel(hssr, ssic)
                    dimension(rhssr) == 0 && continue


                    print("- QN: $qn")
                    print("\ttsym: $tsym_irrep_index/$(num_irreps(tsym))")
                    print("\tk: $(fractional_momentum(tsym, tsym_irrep_index))")
                    print("\tpsym: $(symmetry(psym_little).hermann_mauguin)")
                    print("\t$psym_irrep_index/$(num_irreps(psym_little))")
                    print("\tdimension:$(dimension(rhssr))")
                    println()
                    m = Matrix(represent(rhssr, j1))
                    m2 = Matrix(represent(rhssr2, j1))
                    append!(alleigenvalues2, eigvals(Hermitian(m)))
                    append!(alleigenvalues3, eigvals(Hermitian(m2)))
                end
            end # for psym_irrep_index
        end # for tsym_irrep_index
    end
    sort!(alleigenvalues2)
    sort!(alleigenvalues3)

    @show length(alleigenvalues2)
    @show length(alleigenvalues3)
    @show norm(alleigenvalues1 - alleigenvalues2)
    @show norm(alleigenvalues1 - alleigenvalues3)
end

let
    println("## Symmorphic Space Symmetry")
    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector);
        for ssic in get_irrep_components(SymmorphicSymmetryEmbedding(tsymbed, psymbed))
            rhssr = symmetry_reduce_serial(hssr, ssic)
            rhssr2 = symmetry_reduce_parallel(hssr, ssic)
            dimension(rhssr) == 0 && continue
            print("- QN: $qn")
            print("\ttsym: $(ssic.normal.irrep_index)/$(num_irreps(tsym))")
            print("\tpsym: $(symmetry(ssic.rest.symmetry).hermann_mauguin)")
            print("\t$(ssic.rest.irrep_index)/$(num_irreps(ssic.rest.symmetry))")
            print("\tdimension:$(dimension(rhssr))")
            println()
            m = Matrix(represent(rhssr, j1))
            m2 = Matrix(represent(rhssr2, j1))
            append!(alleigenvalues2, eigvals(Hermitian(m)))
            append!(alleigenvalues3, eigvals(Hermitian(m2)))
        end # for tsym_irrep_index
    end
    sort!(alleigenvalues2)
    sort!(alleigenvalues3)

    @show length(alleigenvalues2)
    @show length(alleigenvalues3)
    @show norm(alleigenvalues1 - alleigenvalues2)
    @show norm(alleigenvalues1 - alleigenvalues3)
end
