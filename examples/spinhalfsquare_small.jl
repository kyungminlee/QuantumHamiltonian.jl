using SparseArrays
using LinearAlgebra
using QuantumHamiltonian
using LatticeTools

@show  Threads.nthreads()

# Irrep of a direct product of mutually commuting groups: every product of operations, with
# the product of the amplitudes. Each argument is a collection of (operation, amplitude).
function product_irrep(irreps...)
    combinations = vec(collect(Iterators.product(irreps...)))
    symops = [prod(op for (op, amp) in x) for x in combinations]
    amplitudes = [prod(amp for (op, amp) in x) for x in combinations]
    return (symops, amplitudes)
end

## Set up lattice
n1, n2 = 3, 3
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

hsr = represent(hs)
m = Matrix(represent(hsr, j1))
alleigenvalues1 = eigvals(Hermitian(m))
@show length(alleigenvalues1)


## Using translation symmetry only
println("## Translation Symmetry Only")
if true
    global alleigenvalues1

    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector)
        for tsic in get_irrep_components(tsymbed)
            rhssr = symmetry_reduce_serial(hssr, tsic)
            rhssr2 = symmetry_reduce_parallel(hssr, tsic)
            dimension(rhssr) == 0 && continue
            local m = Matrix(represent(rhssr, j1))
            m2 = Matrix(represent(rhssr2, j1))
            append!(alleigenvalues2, eigvals(Hermitian(m)))
            append!(alleigenvalues3, eigvals(Hermitian(m2)))
        end
    end
    sort!(alleigenvalues2)
    sort!(alleigenvalues3)

    @show length(alleigenvalues2)
    @show length(alleigenvalues3)
    @show norm(alleigenvalues1 - alleigenvalues2)
    @show norm(alleigenvalues1 - alleigenvalues3)
end


if true
    println("## Point Symmetry Only")
    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector);
        for psic in get_irrep_components(psymbed)
            rhssr = symmetry_reduce_serial(hssr, psic)
            rhssr2 = symmetry_reduce_parallel(hssr, psic)
            dimension(rhssr) == 0 && continue
            local m = Matrix(represent(rhssr, j1))
            m2 = Matrix(represent(rhssr2, j1))
            append!(alleigenvalues2, eigvals(Hermitian(m)))
            append!(alleigenvalues3, eigvals(Hermitian(m2)))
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
        for tsic in get_irrep_components(tsymbed)
            psymbed_little = little_symmetry(tsic, psymbed)
            for psic in get_irrep_components(psymbed_little)
                ssic = SymmorphicIrrepComponent(tsic, psic)
                rhssr = symmetry_reduce_serial(hssr, ssic)
                rhssr2 = symmetry_reduce_parallel(hssr, ssic)
                dimension(rhssr) == 0 && continue
                local m = Matrix(represent(rhssr, j1))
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

ssymbed = SymmorphicSymmetryEmbedding(tsymbed, psymbed)

println("## Symmorphic Space Symmetry (S = T ⋊ P)")
let
    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector);
        for ssic in get_irrep_components(ssymbed)
            rhssr = symmetry_reduce_serial(hssr, ssic)
            rhssr2 = symmetry_reduce_parallel(hssr, ssic)
            dimension(rhssr) == 0 && continue
            local m = Matrix(represent(rhssr, j1))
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


## Use all three

println("## Translation AND Point AND BitFlip Symmetry")
let
    alleigenvalues2 = Float64[]
    alleigenvalues3 = Float64[]
    for qn in quantum_number_sectors(hs)
        hssr = represent(hs, [qn], UInt, DictIndexedVector);
        for tsic in get_irrep_components(tsymbed)
            tsym_irrep = collect(get_irrep_iterator(tsic))
            psymbed_little = little_symmetry(tsic, psymbed)
            for psic in get_irrep_components(psymbed_little)
                psym_irrep = collect(get_irrep_iterator(psic))
                if qn[1] == 0
                    for flip_irrep in [ [(GlobalBitFlip(false), 1), (GlobalBitFlip(true), 1)],
                                        [(GlobalBitFlip(false), 1), (GlobalBitFlip(true), -1)] ]
                        symops, amplitudes = product_irrep(tsym_irrep, psym_irrep, flip_irrep)
                        rhssr = symmetry_reduce_serial(hssr, symops, amplitudes)
                        rhssr2 = symmetry_reduce_parallel(hssr, symops, amplitudes)
                        dimension(rhssr) == 0 && continue
                        local m = Matrix(represent(rhssr, j1))
                        m2 = Matrix(represent(rhssr2, j1))
                        append!(alleigenvalues2, eigvals(Hermitian(m)))
                        append!(alleigenvalues3, eigvals(Hermitian(m2)))
                    end
                else
                    symops, amplitudes = product_irrep(tsym_irrep, psym_irrep)
                    rhssr = symmetry_reduce_serial(hssr, symops, amplitudes)
                    rhssr2 = symmetry_reduce_parallel(hssr, symops, amplitudes)
                    dimension(rhssr) == 0 && continue
                    local m = Matrix(represent(rhssr, j1))
                    m2 = Matrix(represent(rhssr2, j1))
                    append!(alleigenvalues2, eigvals(Hermitian(m)))
                    append!(alleigenvalues3, eigvals(Hermitian(m2)))                        
                end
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
