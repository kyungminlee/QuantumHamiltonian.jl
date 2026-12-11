using Test
using QuantumHamiltonian

using QuantumHamiltonian.Toolkit: pauli_matrix

@testset "Operator Application" begin
    
    @testset "spinhalf" begin
        QN = Tuple{Int}
        up = State("Up", 1)
        dn = State("Dn", -1)
        spin_site = Site([up, dn])
        hs = HilbertSpace([spin_site, spin_site, spin_site, spin_site])
        σ(i::Integer, j::Symbol) = pauli_matrix(hs, i, j)
        
        hsr = represent(hs, [0])
        psi = SparseState{Float64, UInt}(UInt(0b0011) => 2.0, UInt(0b0101) => 10.0)
        
        @testset "apply" begin
            
            @test apply(psi, NullOperator()) == SparseState{Float64, UInt}()
            
            @test apply(psi, σ(1, :+)) == SparseState{Float64, UInt}()
            @test apply(psi, σ(1, :-)) == SparseState{Float64, UInt}(UInt(0b0010) => 2.0, UInt(0b0100) => 10.0)
            
            @test apply(psi, σ(2, :+)) == SparseState{Float64, UInt}(UInt(0b0111) => 10.0)
            @test apply(psi, σ(2, :-)) == SparseState{Float64, UInt}(UInt(0b0001) => 2.0)
            
            @test apply(NullOperator(), psi) == SparseState{Float64, UInt}()
            
            @test apply(σ(1, :+), psi) == SparseState{Float64, UInt}(UInt(0b0010) => 2.0, UInt(0b0100) => 10.0)
            @test apply(σ(1, :-), psi) == SparseState{Float64, UInt}()
            
            @test apply(σ(2, :+), psi) == SparseState{Float64, UInt}(UInt(0b0001) => 2.0)
            @test apply(σ(2, :-), psi) == SparseState{Float64, UInt}(UInt(0b0111) => 10.0)
            
            for i1 in 1:4, j1 in [:x, :y, :z, :+, :-]
                for i2 in 1:4, j2 in [:x, :y, :z, :+, :-]
                    let
                        ϕ1 = apply(apply(psi, σ(i1, j1)), σ(i2, j2))
                        ϕ2 = apply(psi, σ(i1, j1) * σ(i2,j2))
                        @test ϕ1 == ϕ2
                    end
                    let
                        ϕ1 = apply(σ(i1, j1), apply(σ(i2, j2), psi))
                        ϕ2 = apply(σ(i1, j1) * σ(i2,j2), psi)
                        @test ϕ1 == ϕ2
                    end
                end
            end
        end
        
        @testset "apply!" begin
            let
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, psi, NullOperator())
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, NullOperator(), psi)
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
            end
            
            let
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, psi, σ(1, :+))
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, σ(1, :+), psi)
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 2.25, UInt(0b0100) => 10.0)
            end
            
            let
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, psi, σ(1, :-))
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 2.25, UInt(0b0100) => 10.0)
                
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, σ(1, :-), psi)
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
            end
            
            let
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, psi, σ(2, :+))
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 0.25, UInt(0b0111) => 10.0)
                
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, σ(2, :+), psi)
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 0.25, UInt(0b0001) => 2.0)
            end
            
            let
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, psi, σ(2, :-))
                @test psi2 == SparseState{Float64, UInt}(UInt(0b0010) => 0.25, UInt(0b0001) => 2.0)
                
                psi2 = SparseState{Float64, UInt}(UInt(0b0010) => 0.25)
                apply!(psi2, σ(2, :-), psi)
                @test psi2 == SparseState{Float64, UInt}( UInt(0b0010) => 0.25, UInt(0b0111) => 10.0)
            end
            
            for i1 in 1:4, j1 in [:x, :z]
                ϕ1 = SparseState{ComplexF64, UInt}()
                ϕ2 = SparseState{ComplexF64, UInt}()
                apply!(ϕ1, psi, σ(i1, j1))
                apply!(ϕ2, σ(i1, j1), psi)
                @test ϕ1 == ϕ2
            end
            
            for i1 in 1:4, j1 in [:x, :y, :z, :+, :-]
                ϕ1 = apply(psi, σ(i1, j1))
                ϕ2 = SparseState{ComplexF64, UInt}()
                apply!(ϕ2, psi, σ(i1, j1))
                @test ϕ1 == ϕ2
            end
            
            let
                psi2 = SparseState{ComplexF64, UInt}(UInt(0b0010) => 0.25)
                psi3 = apply(psi2, σ(2, :y))
                psi4 = SparseState{Float64, UInt}()
                @test_throws InexactError apply!(psi4, psi2, σ(2, :y))
                # TODO more
            end
        end # testset apply!
        
        
                end
            end
            