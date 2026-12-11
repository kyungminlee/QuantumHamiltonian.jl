using Test
using QuantumHamiltonian

using LinearAlgebra
using LatticeTools

# Spectrum-level check of the symmorphic space-group reduction.
#
# For each cluster, in a fixed-Sz sector, the Hamiltonian is block-diagonalized
# over every irrep component of the symmorphic symmetry (translation ⋊ point).
# The checks are
#   1. sector dimensions sum to the full dimension,
#   2. the sorted concatenation of all sector spectra equals the full spectrum,
#   3. the components of one (momentum, little-group irrep) pair have equal spectra.
# Nothing here depends on the order or labelling of the irreps.

@testset "symmetry spectrum" begin
    tol = 1E-8

    # All pairs of sites grouped by minimum-image distance.
    # Returns a sorted list of (distance, [(i, j, multiplicity), ...]), i < j,
    # where multiplicity counts the periodic images of j at that distance from i.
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

    # XXZ model with first and second neighbor couplings.
    function make_hamiltonian(lattice::Lattice, σ; J1=1.0, J2=0.37, Δ=0.71)
        shells = distance_shells(lattice)
        hamiltonian = NullOperator()
        for (J, (_, bonds)) in zip((J1, J2), shells)
            for (i, j, m) in bonds
                hamiltonian += (J * m) * (σ(i, :x) * σ(j, :x) + σ(i, :y) * σ(j, :y) + Δ * σ(i, :z) * σ(j, :z))
            end
        end
        return simplify(hamiltonian)
    end

    function make_chain(n::Integer)
        unitcell = makeunitcell(1.0; SiteType=String)
        addsite!(unitcell, "Spin", FractCoord([0], [0.0]))
        lattice = make_lattice(unitcell, n)
        psym = project(PointSymmetryDatabase.find("-1"), [1 0 0;])
        return (lattice, psym)
    end

    function make_square(n::Integer)
        unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(unitcell, "Spin", FractCoord([0, 0], [0.0, 0.0]))
        lattice = make_lattice(unitcell, [n 0; 0 n])
        psym = PointSymmetryDatabase.find2d("4mm")
        return (lattice, psym)
    end

    function make_triangular(n::Integer)
        unitcell = makeunitcell([1 -0.5; 0 0.5*sqrt(3.0)]; SiteType=String)
        addsite!(unitcell, "Spin", FractCoord([0, 0], [0.0, 0.0]))
        lattice = make_lattice(unitcell, [n 0; 0 n])
        psym = PointSymmetryDatabase.find2d("6mm")
        return (lattice, psym)
    end

    function make_kagome(n::Integer)
        unitcell = makeunitcell([1 -0.5; 0 0.5*sqrt(3.0)]; SiteType=String)
        addsite!(unitcell, "A", carte2fract(unitcell, [0.5, 0.0]))
        addsite!(unitcell, "B", carte2fract(unitcell, [0.25, 0.25*sqrt(3.0)]))
        addsite!(unitcell, "C", carte2fract(unitcell, [0.5+0.25, 0.25*sqrt(3.0)]))
        lattice = make_lattice(unitcell, [n 0; 0 n])
        psym = PointSymmetryDatabase.find2d("6mm")
        return (lattice, psym)
    end

    # Simple cubic lattice with an arbitrary supercell shape.
    function make_cubic(shape::AbstractMatrix{<:Integer}, point_group::AbstractString)
        unitcell = makeunitcell([1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]; SiteType=String)
        addsite!(unitcell, "Spin", FractCoord([0, 0, 0], [0.0, 0.0, 0.0]))
        lattice = make_lattice(unitcell, shape)
        psym = PointSymmetryDatabase.find(point_group)
        return (lattice, psym)
    end

    # (name, (lattice, point symmetry), number of up spins)
    cases = [
        ("chain 8, -1", make_chain(8), 4),
        ("square 3x3, 4mm", make_square(3), 4),
        ("square 4x4, 4mm", make_square(4), 3),
        ("triangular 3x3, 6mm", make_triangular(3), 4),
        ("kagome 2x2, 6mm", make_kagome(2), 3),
        ("cubic fcc-shaped 16, m-3m", make_cubic([0 2 2; 2 0 2; 2 2 0], "m-3m"), 3),
        ("cubic bcc-shaped 32, m-3m", make_cubic([-2 2 2; 2 -2 2; 2 2 -2], "m-3m"), 2),
    ]

    @testset "$name" for (name, (lattice, psym), n_up) in cases
        n_sites = numsites(lattice.supercell)
        tsym = FiniteTranslationSymmetry(lattice)
        tsymbed = embed(lattice, tsym)
        psymbed = embed(lattice, psym)
        ssymbed = SymmorphicSymmetryEmbedding(tsymbed, psymbed)

        (hs, σ) = QuantumHamiltonian.Toolkit.spin_half_system(n_sites)
        hamiltonian = make_hamiltonian(lattice, σ)

        hsr = represent(hs, [(2 * n_up - n_sites,)])
        @test dimension(hsr) == binomial(n_sites, n_up)

        full_matrix = Matrix(represent(hsr, hamiltonian))
        @test isapprox(full_matrix, adjoint(full_matrix); atol=tol)
        full_spectrum = eigvals(Hermitian(full_matrix))

        # The Hamiltonian has the symmetry.
        for g in generator_elements(tsymbed)
            @test isinvariant(hs, g, hamiltonian)
        end
        for g in generator_elements(psymbed)
            @test isinvariant(hs, g, hamiltonian)
        end

        total_dimension = 0
        all_eigenvalues = Float64[]
        # (translation irrep, little group irrep) => spectrum of each component
        sector_spectra = Dict{Tuple{Int, Int}, Vector{Vector{Float64}}}()
        for ssic in get_irrep_components(ssymbed)
            symops_and_amplitudes = [
                (x, y) for (x, y) in get_irrep_iterator(ssic)
                if !isapprox(y, zero(y); atol=tol)
            ]
            symops = [x for (x, y) in symops_and_amplitudes]
            amplitudes = [y for (x, y) in symops_and_amplitudes]
            rhsr = symmetry_reduce(hsr, symops, amplitudes)

            total_dimension += dimension(rhsr)
            sector_matrix = Matrix(represent(rhsr, hamiltonian))
            @test isapprox(sector_matrix, adjoint(sector_matrix); atol=tol)
            sector_spectrum = eigvals(Hermitian(sector_matrix))
            append!(all_eigenvalues, sector_spectrum)

            key = (ssic.normal.irrep_index, ssic.rest.irrep_index)
            push!(get!(sector_spectra, key, Vector{Float64}[]), sector_spectrum)
        end
        sort!(all_eigenvalues)

        @test total_dimension == dimension(hsr)
        @test length(all_eigenvalues) == length(full_spectrum)
        @test isapprox(all_eigenvalues, full_spectrum; atol=tol)

        for (key, spectra) in sector_spectra
            for spectrum in spectra[2:end]
                @test length(spectrum) == length(spectra[1])
                @test isapprox(spectrum, spectra[1]; atol=tol)
            end
        end
    end
end
