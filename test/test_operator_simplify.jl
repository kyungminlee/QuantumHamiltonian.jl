using Test
using QuantumHamiltonian
using LinearAlgebra: ishermitian, issymmetric

using QuantumHamiltonian.Toolkit: pauli_matrix

@testset "simplify" begin
    nop = NullOperator()
    @test simplify(nop) == nop
    
    @testset "spinhalf" begin
        
        QN = Int
        up = State("Up", QN( 1))
        dn = State("Dn", QN(-1))
        spin_site = Site([up, dn])
        n = 4
        hs = HilbertSpace([spin_site, spin_site, spin_site, spin_site])
        
        σ(i::Integer, j::Symbol) = pauli_matrix(hs, i, j)
        
        let
            A = σ(1, :x)
            @test isa(A + A, SumOperator)
        end
        
        @testset "pureop" begin
            @test simplify(PureOperator{Float64, UInt}(UInt(0x0), UInt(0x0), UInt(0x0), 0.0)) == NullOperator()
            @testset "zero" begin
                s1 = σ(1, :+) * (0.0 + 0.0im)
                @test isa(s1, PureOperator{ComplexF64, UInt})
                s1s = simplify(s1)
                @test isa(s1s, NullOperator)
            end
            @testset "complex" begin
                s1 = σ(1, :+) * (1.0 + 0.0im)
                @test isa(s1, PureOperator{ComplexF64, UInt})
                s1s = simplify(s1)
                @test isa(s1s, PureOperator{Float64, UInt})
                s2 = σ(1, :+) * (1.0 + 0.5im)
                @test isa(s2, PureOperator{ComplexF64, UInt})
                s2s = simplify(s2)
                @test isa(s2s, PureOperator{ComplexF64, UInt})
                @test s2 == s2s
            end
        end
        
        @testset "sumop" begin
            @test simplify(SumOperator{Float64, UInt}([])) == NullOperator()
            @test simplify(0 * σ(1, :+) + 0 * σ(1, :+)) == NullOperator()
            @testset "tol" begin
                s = σ(1, :+) + 1E-10 * σ(2, :+)
                @test isa(simplify(s), PureOperator{Float64, UInt})
                @test isa(simplify(s; tol=1E-2), PureOperator{Float64, UInt})
                # a tolerance tighter than the default keeps the small term
                @test isa(simplify(s; tol=1E-12), SumOperator{Float64, UInt})
                @test isa(simplify(s; tol=0), SumOperator{Float64, UInt})
            end
            @testset "complex_nonvanish" begin
                s = σ(1, :+) + σ(1, :+) * (1.0 + 1.0im)
                @test isa(s, SumOperator{ComplexF64, UInt})
                ss = simplify(s)
                @test isa(ss, PureOperator{ComplexF64, UInt})
                @test isa(simplify(s-s), NullOperator)
            end
            @testset "complex_vanish" begin
                s = σ(1, :+) + σ(1, :+) * (1.0 + 0.0im)
                @test isa(s, SumOperator{ComplexF64, UInt})
                ss = simplify(s)
                @test isa(ss, PureOperator{Float64, UInt})
                @test isa(simplify(s-s), NullOperator)
            end
        end
        
        @testset "heisenberg" begin
            heisenberg = sum(2 * σ(i, :+) * σ( mod(i, n) + 1, :-) for i in 1:n)
            heisenberg += sum(2 * σ(i, :-) * σ( mod(i, n) + 1, :+) for i in 1:n)
            heisenberg += sum(σ(i, :z) * σ( mod(i, n) + 1, :z) for i in 1:n)
            heisenberg2 = sum(σ(i, j) * σ(mod(i,n)+1, j) for i in 1:n, j in [:x, :y, :z])
            heisenberg3 = simplify(heisenberg)
            heisenberg4 = simplify(heisenberg2)
            
            @test heisenberg != heisenberg2
            @test length(heisenberg.terms) < length(heisenberg2.terms)
            @test Set(heisenberg.terms) != Set(heisenberg2.terms)
            @test Set(heisenberg.terms) == Set(heisenberg3.terms)
            @test Set(heisenberg.terms) == Set(heisenberg4.terms)
            @test heisenberg3 == heisenberg4
            
            @test simplify(heisenberg3 + heisenberg4) == simplify(2 * heisenberg3)
            @test simplify(heisenberg3 - heisenberg3) == NullOperator()
        end

        @testset "canonicalize" begin
            hsr = represent(hs)
            mat(op) = Matrix(represent(hsr, op))
            @test canonicalize(NullOperator()) == NullOperator()

            # zero, though simplify does not see it
            z1 = σ(1, :x) * σ(1, :x) - 1
            @test !isa(simplify(z1), NullOperator)
            @test canonicalize(z1) == NullOperator()
            @test iszero(z1)
            z2 = σ(1, :+) * σ(1, :-) + σ(1, :-) * σ(1, :+) - 1
            @test canonicalize(z2) == NullOperator()
            @test iszero(z2)
            @test !iszero(z2 + 1e-14 * σ(2, :z))
            @test iszero(σ(1, :x) - σ(1, :x))
            @test !iszero(σ(1, :x) + σ(1, :x))

            # no |0⟩⟨0| left, same matrix
            heisenberg = sum(σ(i, j) * σ(mod(i,n)+1, j) for i in 1:n, j in [:x, :y, :z])
            for op in [heisenberg, heisenberg * heisenberg, σ(1, :+) * σ(2, :z) + 2im * σ(3, :-)]
                c = canonicalize(op)
                @test mat(c) ≈ mat(op)
                @test all(t.bitmask & ~t.bitrow & ~t.bitcol == 0 for t in c.terms)
                @test canonicalize(c) == c
            end
            @test length(canonicalize(heisenberg).terms) < length(simplify(heisenberg).terms)
            @test canonicalize(heisenberg * heisenberg) ==
                canonicalize(simplify(heisenberg * heisenberg))

            # pure operator, scalar types
            p0 = σ(1, :+) * σ(1, :-)   # |Up⟩⟨Up|, a projector onto the bit value 0
            @test isa(canonicalize(p0), SumOperator)
            @test mat(canonicalize(p0)) ≈ mat(p0)
            @test isa(canonicalize((1.0 + 0.0im) * σ(1, :z)), SumOperator{Float64})
            @test isa(canonicalize(1.0im * σ(1, :z)), SumOperator{ComplexF64})
            @test isa(canonicalize(represent(hsr, z1)).operator, NullOperator)

            # hermiticity and symmetry
            @test ishermitian(σ(1, :+) * σ(1, :-) + σ(1, :-) * σ(1, :+))
            @test ishermitian(heisenberg * heisenberg)
            @test !ishermitian(σ(1, :+))
            @test issymmetric(σ(1, :x) * σ(2, :x) + σ(1, :y) * σ(2, :y))
            @test !issymmetric(σ(1, :y))
        end
        
        
    end
end
