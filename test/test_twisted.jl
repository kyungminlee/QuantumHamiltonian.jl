using Test
using LinearAlgebra
using SparseArrays
using GroupTools
using LatticeTools
using QuantumHamiltonian

@testset "twisted boundary condition" begin
    charge(qn) = (qn[1] + 1) ÷ 2

    site_position(lattice, name, R) = let fc = getsitecoord(lattice.unitcell, name)
        R + fc.whole + fc.fraction
    end

    # Hamiltonian in the uniform gauge. bonds: (from, to, cell displacement, hopping, interaction)
    function make_hamiltonian(lattice, σ, twist, bonds)
        kappa = twist_momentum(lattice, twist)
        supercell = lattice.supercell
        H = NullOperator()
        for i in 1:numsites(supercell)
            (name, R) = getsitename(supercell, i)
            for (from, to, dR, t, J) in bonds
                from == name || continue
                j = getsiteindex(supercell, (to, lattice.hypercube.wrap(R + dR)[2]))
                d = site_position(lattice, to, R + dR) - site_position(lattice, name, R)
                ϕ = cis(-2π * dot(kappa, d))
                H += t * (ϕ * σ(j, :+) * σ(i, :-) + conj(ϕ) * σ(i, :+) * σ(j, :-)) + J * σ(i, :z) * σ(j, :z)
            end
        end
        return simplify(H)
    end

    # The sectors of the translation and of the twisted little point group contain every
    # eigenvalue of every charge sector exactly once.
    function test_spectrum(lattice, psym, twist, H, hs)
        tsym = FiniteTranslationSymmetry(lattice)
        tsymbed = embed(lattice, tsym)
        psymbed = embed(lattice, psym)
        n = numsites(lattice.supercell)
        nontrivial = false
        for qn in quantum_number_sectors(hs)
            hsr = represent(hs, [qn])
            N = (qn[1] + n) ÷ 2
            Hmat = sparse(represent(hsr, H))
            eigenvalues = eigvals(Hermitian(Matrix(Hmat)))
            collected = Float64[]
            for tsic in get_irrep_components(tsymbed)
                little = twisted_little_group_elements(tsymbed, tsic.irrep_index, psymbed, twist, N)
                @test little == twisted_little_group_elements(tsym, tsic.irrep_index, psym, twist, N)
                @test 1 in little
                lpsym = little_symmetry(tsym, psym, little)
                lpsymbed = embed(lattice, lpsym)
                nontrivial |= length(little) > 1
                for psic in get_irrep_components(lpsymbed)
                    pairs = twisted_irrep_iterator(hs, tsic, psic, twist; charge=charge, total_charge=N)
                    operations, amplitudes = first.(pairs), last.(pairs)
                    @test length(pairs) == group_order(tsym) * group_order(lpsym)
                    @test isone(amplitudes[1])
                    @test all(isinvariant(hs, op, H) for op in operations)
                    if irrep_dimension(lpsym, psic.irrep_index) == 1
                        rhsr = symmetry_reduce(hsr, operations, amplitudes)
                        if dimension(rhsr) > 0
                            append!(collected, eigvals(Hermitian(Matrix(represent(rhsr, H)))))
                        end
                    else
                        V = symmetry_projection(hsr, operations, amplitudes)
                        if size(V, 2) > 0
                            append!(collected, eigvals(Hermitian(Matrix(V' * Hmat * V))))
                        end
                    end
                end
            end
            @test length(collected) == length(eigenvalues)
            if length(collected) == length(eigenvalues)
                @test sort(collected) ≈ eigenvalues atol=1E-10
            end
        end
        @test nontrivial
    end

    @testset "gauge_transformation" begin
        hs, σ = QuantumHamiltonian.Toolkit.spin_half_system(3)
        g = gauge_transformation(hs, [[0], [1//2], [1]], [1//4]; charge=charge)
        @test g isa LocalGeneralizedPermutation
        up, dn = 0b0, 0b1   # the first state of the site of the toolkit is up
        @test get_quantum_number(hs.sites[1], 1) == (1,)
        @test symmetry_apply(hs, g, UInt(0b111)) == (UInt(0b111), 1)
        @test symmetry_apply(hs, g, UInt(0b101))[1] == UInt(0b101)
        @test symmetry_apply(hs, g, UInt(0b101))[2] ≈ cis(2π * (1//8))
        @test symmetry_apply(hs, g, UInt(0b000))[2] ≈ cis(2π * (3//8))
        @test gauge_transformation(hs, [[0.0], [0.5], [1.0]], [1//4]; charge=charge) == g

        uc = makeunitcell(1.0; SiteType=String)
        addsite!(uc, "A", FractCoord([0], [0//1]))
        addsite!(uc, "B", FractCoord([0], [1//2]))
        lattice = makelattice(uc, 2)
        hs4, _ = QuantumHamiltonian.Toolkit.spin_half_system(4)
        positions = [site_position(lattice, getsitename(lattice.supercell, i)...) for i in 1:4]
        @test gauge_transformation(hs4, lattice, [1//2]; charge=charge) ==
            gauge_transformation(hs4, positions, [1//2]; charge=charge)

        @test_throws ArgumentError gauge_transformation(hs, [[0], [1]], [1//4]; charge=charge)
        @test_throws ArgumentError gauge_transformation(hs, [[0], [1], [2]], [0.25]; charge=charge)
        @test_throws ArgumentError gauge_transformation(hs, [[0], [1], [2]], [1//4]; charge=qn -> qn[1] // 2)
        @test_throws DimensionMismatch gauge_transformation(hs, [[0], [1], [2]], [1//4, 0]; charge=charge)
    end

    @testset "symmetry_apply to operators" begin
        hs, σ = QuantumHamiltonian.Toolkit.spin_half_system(3)
        hsr = represent(hs)
        g = gauge_transformation(hs, [[0], [1], [2]], [1//3]; charge=charge)
        p = SitePermutation([2, 3, 1])
        op = simplify(0.3 * σ(1, :+) * σ(2, :-) + 0.7im * σ(2, :+) * σ(3, :-) + 0.2 * σ(1, :z) + σ(3, :x))
        matrix_of(symop) = let m = zeros(ComplexF64, dimension(hsr), dimension(hsr))
            for (icol, bvec) in enumerate(get_basis_list(hsr))
                (bvec2, amplitude) = symmetry_apply(hs, symop, bvec)
                m[get_basis_index_amplitude(hsr, bvec2).index, icol] = amplitude
            end
            m
        end
        for symop in [g, p, ProductOperation(g, p), ProductOperation(p, g, p), DirectProductOperation(g, Phase(1//3))]
            U = matrix_of(symop)
            @test Matrix(represent(hsr, symmetry_apply(hs, symop, op))) ≈ U * Matrix(represent(hsr, op)) * U'
        end
        @test symmetry_apply(hs, Phase(1//3), op) == op
        @test isinvariant(hs, g, simplify(σ(1, :z) * σ(2, :z)))
        @test !isinvariant(hs, g, simplify(σ(1, :+) * σ(2, :-)))
        @test_throws ArgumentError symmetry_apply(hs, LocalGeneralizedPermutation(g.operations[1:2]), op)
    end

    @testset "chain" begin
        uc = makeunitcell(1.0; SiteType=String)
        addsite!(uc, "S", FractCoord([0], [0//1]))
        lattice = makelattice(uc, 6)
        psym = project(PointSymmetryDatabase.find("-1"), [1 0 0;])
        psymbed = embed(lattice, psym)
        hs, σ = QuantumHamiltonian.Toolkit.spin_half_system(6)
        bonds = [("S", "S", [1], 0.5, 0.3), ("S", "S", [2], 0.2, 0.0)]

        twist = [1//2]
        H = make_hamiltonian(lattice, σ, twist, bonds)
        @test !isinvariant(hs, psymbed, H)
        operations = twisted_point_operations(hs, psymbed, twist; charge=charge)
        @test length(operations) == 2
        @test all(isinvariant(hs, op, H) for op in operations)
        test_spectrum(lattice, psym, twist, H, hs)

        # without a twist, they are the point operations
        H0 = make_hamiltonian(lattice, σ, [0], bonds)
        for (op, p) in zip(twisted_point_operations(hs, psymbed, [0]; charge=charge), elements(psymbed))
            @test isidentity(op.operations[1])
            @test op.operations[2] == p
            @test isinvariant(hs, op, H0)
        end

        # a twist which the inversion does not map to itself
        @test_throws ArgumentError twisted_point_operations(hs, psymbed, [1//3]; charge=charge)
        @test_throws ArgumentError twisted_point_operations(hs, psymbed, [0.5]; charge=charge)
        tsymbed = embed(lattice, FiniteTranslationSymmetry(lattice))
        for i in 1:6, N in 0:6
            @test twisted_little_group_elements(tsymbed, i, psymbed, [1//3], N) == [1]
        end
        # the little group depends on the total charge
        @test twisted_little_group_elements(tsymbed, 1, psymbed, twist, 0) == [1, 2]
        @test twisted_little_group_elements(tsymbed, 1, psymbed, twist, 1) == [1]
        tsic = first(get_irrep_components(tsymbed))
        psic = first(get_irrep_components(psymbed))
        @test_throws ArgumentError twisted_irrep_iterator(hs, tsic, psic, twist; charge=charge, total_charge=1)
        @test_throws ArgumentError twisted_irrep_iterator(hs, tsic, psic, [0.5]; charge=charge, total_charge=0)
    end

    @testset "chain with two sites in the unit cell" begin
        uc = makeunitcell(1.0; SiteType=String)
        addsite!(uc, "A", FractCoord([0], [0//1]))
        addsite!(uc, "B", FractCoord([0], [1//2]))
        lattice = makelattice(uc, 4)
        psym = project(PointSymmetryDatabase.find("-1"), [1 0 0;])
        hs, σ = QuantumHamiltonian.Toolkit.spin_half_system(8)
        twist = [1//2]
        H = make_hamiltonian(lattice, σ, twist, [("A", "B", [0], 0.5, 0.3), ("B", "A", [1], 0.5, 0.3), ("A", "A", [1], 0.2, 0.1)])
        @test !isinvariant(hs, embed(lattice, psym), H)
        test_spectrum(lattice, psym, twist, H, hs)
    end

    @testset "square lattice" begin
        uc = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(uc, "S", FractCoord([0, 0], [0//1, 0//1]))
        lattice = makelattice(uc, [2 2; -2 2])
        psym = project(PointSymmetryDatabase.find("4mm"), [1 0 0; 0 1 0])
        hs, σ = QuantumHamiltonian.Toolkit.spin_half_system(8)
        twist = [1//2, 1//2]
        H = make_hamiltonian(lattice, σ, twist, [("S", "S", [1, 0], 0.5, 0.3), ("S", "S", [0, 1], 0.5, 0.3)])
        @test !isinvariant(hs, embed(lattice, psym), H)
        test_spectrum(lattice, psym, twist, H, hs)
    end
end
