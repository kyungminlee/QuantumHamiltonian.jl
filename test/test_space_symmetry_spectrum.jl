using Test
using QuantumHamiltonian

using LinearAlgebra
using SparseArrays
using LatticeTools

# Spectrum-level check of the reduction by a general space group, including nonsymmorphic
# ones (glide planes, screw axes) and point operations about a centre other than the
# origin. For each cluster, in a fixed-Sz sector,
#   1. sector dimensions sum to the full dimension,
#   2. the sorted concatenation of all sector spectra equals the full spectrum,
#   3. the components of one irrep of the little group have equal spectra.
# Every sector is also built with `symmetry_projection`, which agrees with the reduction.
# For P2_13, whose little group at R has irreps which are not induced from one-dimensional
# representations of a subgroup (not monomial), `symmetry_reduce` throws and the sectors
# of those irreps are given by `symmetry_projection` alone.

@testset "space symmetry spectrum" begin
    tol = 1E-8
    RSO = SpaceOperation{Int, Rational{Int}}

    function distance_shells(lattice::Lattice)
        supercell = lattice.supercell
        nsites = numsites(supercell)
        dim = dimension(lattice)
        coords = [fract2carte(supercell, getsitecoord(supercell, i)) for i in 1:nsites]
        images = [
            supercell.latticevectors * collect(n)
            for n in Iterators.product(ntuple(_ -> -2:2, dim)...)
        ]
        shells = Dict{Int, Dict{Tuple{Int, Int}, Int}}()   # key: round(distance * 10^6)
        for i in 1:nsites, j in (i+1):nsites, R in images
            d = norm(coords[j] + R - coords[i])
            key = round(Int, d * 10^6)
            pairs = get!(shells, key, Dict{Tuple{Int, Int}, Int}())
            pairs[(i, j)] = get(pairs, (i, j), 0) + 1
        end
        return [
            (key * 1E-6, sort([(i, j, m) for ((i, j), m) in shells[key]]))
            for key in sort(collect(keys(shells)))
        ]
    end

    # XXZ model on the bonds of the shortest distances
    function make_hamiltonian(lattice::Lattice, σ; couplings=(1.0, 0.37, 0.23), Δ=0.71)
        shells = distance_shells(lattice)
        hamiltonian = NullOperator()
        for (J, (_, bonds)) in zip(couplings, shells)
            for (i, j, m) in bonds
                hamiltonian += (J * m) * (σ(i, :x) * σ(j, :x) + σ(i, :y) * σ(j, :y) + Δ * σ(i, :z) * σ(j, :z))
            end
        end
        return simplify(hamiltonian)
    end

    function make_sites(latticevectors, sites)
        unitcell = makeunitcell(latticevectors; SiteType=String)
        for (i, fc) in enumerate(sites)
            addsite!(unitcell, "S$i", FractCoord(fc))
        end
        return unitcell
    end

    function operation_about(matrix, c)
        c = Rational{Int}.(c)
        return SpaceOperation(Matrix{Int}(matrix), c - matrix * c)
    end

    function find_space_operations(unitcell, matrices, translations)
        out = RSO[]
        for m in matrices
            for t in translations
                op = SpaceOperation(Matrix{Int}(m), Rational{Int}.(t))
                if !isnothing(findsitemap(unitcell, op))
                    push!(out, op)
                    break
                end
            end
        end
        return out
    end

    # chain with two sites per unit cell, inversion centre on a bond
    function make_chain(n::Integer)
        unitcell = make_sites(reshape([1.0], 1, 1), [[0.0], [0.25]])
        return (makelattice(unitcell, reshape([n], 1, 1)), RSO[operation_about(reshape([-1], 1, 1), [1//8])])
    end

    # general position of p2mg: glide plane
    function make_p2mg(shape)
        unitcell = make_sites([1.0 0.0; 0.0 1.3], [[0.1, 0.2], [0.9, 0.8], [0.4, 0.2], [0.6, 0.8]])
        generators = RSO[SpaceOperation([1 0; 0 -1], [1//2, 0//1]), SpaceOperation([-1 0; 0 -1], [0//1, 0//1])]
        return (makelattice(unitcell, shape), generators)
    end

    # Shastry-Sutherland lattice, p4gm
    function make_shastry_sutherland(shape)
        x = 0.2
        unitcell = make_sites([1.0 0.0; 0.0 1.0], [[x, x + 0.5], [1 - x, 0.5 - x], [0.5 - x, x], [x + 0.5, 1 - x]])
        generators = RSO[SpaceOperation([0 -1; 1 0], [0//1, 0//1]), SpaceOperation([-1 0; 0 1], [1//2, 1//2])]
        return (makelattice(unitcell, shape), generators)
    end

    # kagome lattice with the origin at a site: the sixfold axis is at [1/2, 0]
    function make_kagome(shape)
        unitcell = make_sites([1 -0.5; 0 0.5*sqrt(3.0)], [[0.0, 0.0], [0.0, 0.5], [0.5, 0.5]])
        psym = PointSymmetryDatabase.find2d("6mm")
        generators = RSO[operation_about(x.matrix, [1//2, 0//1]) for x in generator_elements(psym)]
        return (makelattice(unitcell, shape), generators)
    end

    # fourfold screw axis, P4_1
    function make_p41(shape)
        unitcell = make_sites(
            [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.7],
            [[0.1, 0.2, 0.05], [0.8, 0.1, 0.3], [0.9, 0.8, 0.55], [0.2, 0.9, 0.8]],
        )
        return (makelattice(unitcell, shape), RSO[SpaceOperation([0 -1 0; 1 0 0; 0 0 1], [0//1, 0//1, 1//4])])
    end

    # hexagonal close-packed, P6_3/mmc
    function make_hcp(shape)
        unitcell = make_sites(
            [1.0 -0.5 0.0; 0.0 0.5*sqrt(3.0) 0.0; 0.0 0.0 1.633],
            [[1/3, 2/3, 1/4], [2/3, 1/3, 3/4]],
        )
        psym = PointSymmetryDatabase.find3d("6/mmm")
        generators = find_space_operations(unitcell, [x.matrix for x in elements(psym)], ([0, 0, 0], [0, 0, 1//2]))
        return (makelattice(unitcell, shape), generators)
    end

    # diamond, Fd-3m, in the primitive cell of the face-centred cubic lattice
    function make_diamond(shape)
        A = [0 1 1; 1 0 1; 1 1 0] .// 2
        unitcell = make_sites(Float64.(A), [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]])
        psym = PointSymmetryDatabase.find3d("m-3m")
        matrices = [Matrix{Int}(inv(A) * x.matrix * A) for x in elements(psym)]
        generators = find_space_operations(unitcell, matrices, ([0, 0, 0], [1//4, 1//4, 1//4]))
        return (makelattice(unitcell, shape), generators)
    end

    # Wyckoff position 4a of P2_13
    function make_p213(shape)
        x = 0.1
        unitcell = make_sites(
            [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0],
            [[x, x, x], [0.5 - x, 1 - x, x + 0.5], [1 - x, x + 0.5, 0.5 - x], [x + 0.5, 0.5 - x, 1 - x]],
        )
        generators = RSO[
            SpaceOperation([0 0 1; 1 0 0; 0 1 0], [0//1, 0//1, 0//1]),
            SpaceOperation([-1 0 0; 0 -1 0; 0 0 1], [1//2, 0//1, 1//2]),
        ]
        return (makelattice(unitcell, shape), generators)
    end

    cube2 = [2 0 0; 0 2 0; 0 0 2]
    # (name, (lattice, generators), number of up spins, number of representatives,
    #  number of irrep components which are not monomial)
    cases = [
        ("chain 2x6, inversion on a bond", make_chain(6), 4, 2, 0),
        ("p2mg 4x2", make_p2mg([2 0; 0 2]), 3, 4, 0),
        ("p2mg 4x(4x2)", make_p2mg([4 0; 0 2]), 2, 4, 0),
        ("Shastry-Sutherland 4x2x2, p4gm", make_shastry_sutherland([2 0; 0 2]), 3, 8, 0),
        ("kagome 3x2x2, origin at a site", make_kagome([2 0; 0 2]), 4, 12, 0),
        ("P4_1 4x(1x1x4)", make_p41([1 0 0; 0 1 0; 0 0 4]), 3, 4, 0),
        ("hcp 2x2x2x2, P6_3/mmc", make_hcp(cube2), 3, 24, 0),
        ("diamond 2x2x2x2, Fd-3m", make_diamond(cube2), 3, 48, 0),
        ("P2_13 4x2x2x2", make_p213(cube2), 2, 12, 6),
    ]

    @testset "$name" for (name, (lattice, generators), n_up, n_rep, n_general) in cases
        n_sites = numsites(lattice.supercell)
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, generators)
        @test length(representatives(ssym)) == n_rep
        ssymbed = embed(lattice, ssym)

        (hs, σ) = QuantumHamiltonian.Toolkit.spin_half_system(n_sites)
        hamiltonian = make_hamiltonian(lattice, σ)

        hsr = represent(hs, [(2 * n_up - n_sites,)])
        @test dimension(hsr) == binomial(n_sites, n_up)

        full_sparse = sparse(represent(hsr, hamiltonian))
        full_matrix = Matrix(full_sparse)
        @test isapprox(full_matrix, adjoint(full_matrix); atol=tol)
        full_spectrum = eigvals(Hermitian(full_matrix))

        @test isinvariant(hs, ssymbed, hamiltonian)

        total_dimension = 0
        all_eigenvalues = Float64[]
        count_general = 0
        projections = SparseMatrixCSC{ComplexF64, Int}[]
        # (momentum, irrep of the little group) => spectrum of each component
        sector_spectra = Dict{Tuple{Int, Vector{ComplexF64}}, Vector{Vector{Float64}}}()
        for ssic in get_irrep_components(ssymbed)
            V = symmetry_projection(hsr, ssic)
            push!(projections, V)
            @test size(V, 1) == dimension(hsr)
            @test isapprox(Matrix(V' * V), I; atol=tol)
            total_dimension += size(V, 2)
            projected_matrix = Matrix(V' * full_sparse * V)
            @test isapprox(projected_matrix, adjoint(projected_matrix); atol=tol)
            # the Hamiltonian does not leave the sector
            @test isapprox(full_sparse * V, V * projected_matrix; atol=tol)
            sector_spectrum = eigvals(Hermitian(projected_matrix))

            if ismonomial(ssic.irrep)
                rhsr = symmetry_reduce(hsr, ssic)
                @test dimension(rhsr) == size(V, 2)
                if dimension(rhsr) > 0
                    sector_matrix = Matrix(represent(rhsr, hamiltonian))
                    @test isapprox(sector_matrix, adjoint(sector_matrix); atol=tol)
                    @test isapprox(eigvals(Hermitian(sector_matrix)), sector_spectrum; atol=tol)
                end
            else
                count_general += 1
                @test_throws ArgumentError symmetry_reduce(hsr, ssic)
            end
            size(V, 2) == 0 && continue
            append!(all_eigenvalues, sector_spectrum)

            key = (ssic.irrep.momentum_index, ssic.irrep.characters)
            push!(get!(sector_spectra, key, Vector{Float64}[]), sector_spectrum)
        end
        sort!(all_eigenvalues)

        @test count_general == n_general
        @test total_dimension == dimension(hsr)
        @test length(all_eigenvalues) == length(full_spectrum)
        @test isapprox(all_eigenvalues, full_spectrum; atol=tol)
        # the sectors are mutually orthogonal and span the space
        let W = hcat(projections...)
            @test size(W) == (dimension(hsr), dimension(hsr))
            @test isapprox(Matrix(W' * W), I; atol=tol)
        end

        for (key, spectra) in sector_spectra
            for spectrum in spectra[2:end]
                @test length(spectrum) == length(spectra[1])
                @test isapprox(spectrum, spectra[1]; atol=tol)
            end
        end
    end
end

@testset "symmetry_projection arguments" begin
    unitcell = makeunitcell(1.0; SiteType=String)
    addsite!(unitcell, "A", FractCoord([0], [0.0]))
    lattice = makelattice(unitcell, 4)
    tsymbed = embed(lattice, FiniteTranslationSymmetry(lattice))
    (hs, σ) = QuantumHamiltonian.Toolkit.spin_half_system(4)
    hsr = represent(hs, [(0,)])
    symops = collect(elements(tsymbed))
    n = length(symops)

    V = symmetry_projection(hsr, symops, ones(n))
    rhsr = symmetry_reduce(hsr, symops, ones(n))
    @test size(V) == (dimension(hsr), dimension(rhsr))
    @test isapprox(Matrix(V' * V), I; atol=1E-8)
    # each column is the uniform superposition of an orbit
    @test all(x -> isapprox(imag(x), 0; atol=1E-8) && real(x) > 0, nonzeros(V))

    @test_throws ArgumentError symmetry_projection(hsr, symops, ones(n - 1))
    @test_throws ArgumentError symmetry_projection(hsr, symops[1:0], Float64[])
    @test_throws ArgumentError symmetry_projection(hsr, symops, zeros(n))
    @test_throws ArgumentError symmetry_projection(hsr, symops, [1.0, 0.3, 0.0, 0.0])  # not a projector
    @test_throws ArgumentError symmetry_projection(rhsr, symops, ones(n))
    # a representation which is not closed under the operations
    let partial = represent(hs, [get_basis_state(hsr, 1)], DictIndexedVector)
        @test_throws ArgumentError symmetry_projection(partial, symops, ones(n))
    end
end
