using Test
using QuantumHamiltonian
using LinearAlgebra
using SparseArrays
using LatticeTools

using QuantumHamiltonian.Toolkit: pauli_matrix, spin_system

@testset "transition_matrix" begin
    n = 4
    unitcell = makeunitcell(1.0; SiteType=String)
    addsite!(unitcell, "Spin", FractCoord([0], [0.0]))
    lattice = make_lattice(unitcell, n)
    tsymbed = embed(lattice, FiniteTranslationSymmetry(lattice))

    spin_site = Site([State("Up", 1), State("Dn", -1)])
    hs = HilbertSpace(repeat([spin_site], n))
    σ = Dict((isite, j) => pauli_matrix(hs, isite, j) for isite in 1:n, j in [:x, :y, :z, :+, :-])
    heisenberg = sum(σ[i, j] * σ[mod(i, n) + 1, j] for i in 1:n, j in [:x, :y, :z])

    full = represent(hs)
    fullmatrix = Matrix(represent(full, heisenberg))
    # column-embedding of a representation in the full space
    function embedding(hsr)
        U = zeros(ComplexF64, dimension(full), dimension(hsr))
        for (ib, b) in enumerate(get_basis_list(full))
            (i, a) = get_basis_index_amplitude(hsr, b)
            i > 0 && (U[ib, i] = a)
        end
        return U
    end

    @testset "sectors" begin
        sectors = Dict(q => represent(HilbertSpaceSector(hs, q)) for q in -n:2:n)
        for q in -n:2:n
            hsr = sectors[q]
            @test transition_matrix(hsr, hsr, heisenberg) == sparse(represent(hsr, heisenberg))
        end
        raise = σ[2, :+]
        for q in -n:2:(n-2)
            m = transition_matrix(sectors[q+2], sectors[q], raise)
            @test size(m) == (dimension(sectors[q+2]), dimension(sectors[q]))
            @test Matrix(m) ≈ embedding(sectors[q+2])' * Matrix(represent(full, raise)) * embedding(sectors[q])
            @test !iszero(m)
            @test iszero(transition_matrix(sectors[q], sectors[q+2], raise))
            @test transition_matrix(sectors[q], sectors[q+2], raise') == sparse(m')
        end
        @test iszero(transition_matrix(sectors[0], sectors[2], NullOperator()))
        @test size(transition_matrix(sectors[0], sectors[2], NullOperator())) == (dimension(sectors[0]), dimension(sectors[2]))
    end

    @testset "symmetry-reduced" begin
        hsr = represent(HilbertSpaceSector(hs, 0))
        symops = elements(tsymbed)
        reduced = [symmetry_reduce(hsr, symops, [m[1, 1] for m in irrep(tsymbed, k)]) for k in 1:n]
        for rhsr in reduced
            U = embedding(rhsr)
            @test U' * U ≈ I
            m = transition_matrix(rhsr, rhsr, heisenberg)
            @test Matrix(m) ≈ U' * fullmatrix * U
            @test Matrix(m) ≈ Matrix(represent(rhsr, heisenberg))
        end
        # an operator that does not commute with translation connects different irreps
        local_op = σ[1, :z] * σ[2, :z] + σ[1, :+] * σ[3, :-]
        local_matrix = Matrix(represent(full, local_op))
        nonzero = false
        for r in reduced, c in reduced
            m = transition_matrix(r, c, local_op)
            @test Matrix(m) ≈ embedding(r)' * local_matrix * embedding(c)
            r === c || (nonzero |= !iszero(m))
        end
        @test nonzero
        # reduced to unreduced
        for r in reduced
            @test Matrix(transition_matrix(hsr, r, local_op)) ≈ embedding(hsr)' * local_matrix * embedding(r)
        end
    end

    @testset "binary type mismatch" begin
        a = represent(hs, UInt8)
        b = represent(hs, UInt16)
        @test_throws ArgumentError transition_matrix(a, b, pauli_matrix(hs, 1, :z))
    end

    @testset "spin system sectors" begin
        for S in [1//2, 1, 3//2]
            (hs2, spin) = spin_system(3, S)
            for q in quantum_number_sectors(hs2)
                hsr = represent(HilbertSpaceSector(hs2, q))
                twice_sz = Matrix(represent(hsr, 2 * sum(spin(i, :z) for i in 1:3)))
                @test twice_sz ≈ q[1] * I
            end
            qs = sort(quantum_number_sectors(hs2))
            for (q1, q2) in zip(qs[1:end-1], qs[2:end])
                lo = represent(HilbertSpaceSector(hs2, q1))
                hi = represent(HilbertSpaceSector(hs2, q2))
                @test !iszero(transition_matrix(hi, lo, spin(1, :+)))
                @test iszero(transition_matrix(lo, hi, spin(1, :+)))
            end
        end
    end
end
