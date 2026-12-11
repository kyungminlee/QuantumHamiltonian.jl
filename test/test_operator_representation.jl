using Test
using QuantumHamiltonian

using Suppressor
using StaticArrays
using LinearAlgebra
using SparseArrays

using QuantumHamiltonian.Toolkit: pauli_matrix


@testset "OpRep" begin
    @testset "spin half" begin
        up = State("Up", +1)
        dn = State("Dn", -1)
        spinsite = Site([up, dn])
        n_sites = 4
        hs = HilbertSpace([spinsite for i in 1:n_sites])
        hsr = represent(hs)
        
        σ = Dict((isite, j) => pauli_matrix(hs, isite, j)
            for isite in 1:n_sites, j in [:x, :y, :z, :+, :-]);
            
        @testset "constructor" begin
            opr1 = OperatorRepresentation(hsr, σ[1, :x])
            opr2 = represent(hsr, σ[1, :x])
            @test opr1.hilbert_space_representation == hsr
            @test opr1.operator == σ[1, :x]
            @test opr2.hilbert_space_representation == hsr
            @test opr2.operator == σ[1, :x]
            @test opr1 == opr2
            @test get_space(opr1) === hsr
        end
            
        @testset "typetraits" begin
            opr1 = OperatorRepresentation(hsr, σ[1, :x])
            opr2 = OperatorRepresentation(hsr, σ[1, :y])
            OR = typeof(opr1)
            @test spacetype(OR) == typeof(hsr)
            @test operatortype(OR) == typeof(σ[1, :x])
            @test spacetype(opr1) == typeof(hsr)
            @test operatortype(opr1) == typeof(σ[1, :x])
            @test bintype(OR) == UInt
            @test bintype(opr1) == UInt
            
            @test scalartype(opr1) === Int
            @test scalartype(opr2) === Complex{Int}
            @test scalartype(typeof(opr1)) === Int
            @test scalartype(typeof(opr2)) === Complex{Int}
            
            @test valtype(opr1) === Int
            @test valtype(opr2) === Complex{Int}
            @test valtype(typeof(opr1)) === Int
            @test valtype(typeof(opr2)) === Complex{Int}
        end

        @testset "convert" begin
            oprx = OperatorRepresentation(hsr, σ[1, :x])
            @test valtype(oprx) == Int
            oprx2 = convert(AbstractMatrix{Float64}, oprx)
            @test isa(oprx2, OperatorRepresentation)
            @test valtype(oprx2) == Float64
            opry = OperatorRepresentation(hsr, σ[1, :y])
            @test_throws InexactError convert(AbstractMatrix{Float64}, opry)
        end
            
        @testset "show" begin
            opr = OperatorRepresentation(hsr, σ[1, :x])
            show(devnull, MIME("text/plain"), opr)
        end
            
        @testset "properties" begin
            opr = OperatorRepresentation(hsr, σ[1, :x])
            dim = dimension(hsr)
            @test size(opr) == (dim, dim)
            @test size(opr, 1) == dim
            @test size(opr, 2) == dim
            @test_throws BoundsError size(opr, 3)
            
            @test bitwidth(opr) == n_sites
        end
            
        @testset "unary operator" begin
            op = σ[1, :x]
            opr = OperatorRepresentation(hsr, op)
            @test +opr == opr
            @test -opr == represent(hsr, -op)
        end
        
        @testset "binary operator" begin
            op1 = σ[1, :x]
            op2 = σ[3, :z]
            opr1 = OperatorRepresentation(hsr, op1)
            opr2 = OperatorRepresentation(hsr, op2)
            @test opr1 + opr2 == represent(hsr, op1 + op2)
            @test opr1 - opr2 == represent(hsr, op1 - op2)
            @test opr1 * opr2 == represent(hsr, op1 * op2)
            
            opr1 / 10
            @test opr1 * 2 == represent(hsr, op1 * 2)
            @test 2 * opr1 == represent(hsr, 2 * op1)
            
            opr1 / 10
            10 \ opr1
            op1 / 10
            10 \ op1
            
            @test opr1 / 2 == represent(hsr, op1 / 2)
            @test 2 \ opr1 == represent(hsr, 2 \ op1)
            @test opr1 // 2 == represent(hsr, op1 // 2)
            @test valtype(opr1//2) <: Rational{<:Integer}
            
            hs3 = HilbertSpace([spinsite, spinsite])
            op3 = pure_operator(hs3, 1, 1, 1)
            hsr3 = represent(hs3)
            opr3 = represent(hsr3, op3)
            @test_throws ArgumentError opr1 + opr3
            @test_throws ArgumentError opr1 - opr3
            @test_throws ArgumentError opr1 * opr3
        end
        
        @testset "symmetric" begin
            op1 = σ[2, :x]
            op2 = σ[3, :y]
            opr1 = OperatorRepresentation(hsr, op1)
            opr2 = OperatorRepresentation(hsr, op2)
            @test issymmetric(opr1)
            @test !issymmetric(opr2)
            @test ishermitian(opr1)
            @test ishermitian(opr2)
        end
        
        @testset "iterator" begin
            hs2 = HilbertSpace([spinsite, spinsite])
            op2 = pure_operator(hs2, 2, 1, 2)*2.0 + pure_operator(hs2, 2, 2, 1)*3.0 # 2 σ⁻₂ + 3 σ⁺₂
            hsr2 = represent(hs, UInt[0b00, 0b01])
            opr2 = represent(hsr2, op2)
            @test collect(get_row_iterator(opr2, 1)) == [-1 => 2.0]
            @test collect(get_row_iterator(opr2, 2)) == [-1 => 2.0]
            @test collect(get_column_iterator(opr2, 1)) == [-1 => 3.0]
            @test collect(get_column_iterator(opr2, 2)) == [-1 => 3.0]
        end
        
        @testset "get" begin
            opr = OperatorRepresentation(hsr, σ[2, :+]) # non-Hermitian
            dim = dimension(hsr)
            σ₊ = [0 1; 0 0]
            σ₀ = [1 0; 0 1]
            H0 = kron(σ₀, σ₀, σ₊, σ₀)
            
            for s in [sparse, sparse_serial, sparse_parallel]
                opr_s = s(opr)
                @test opr_s == H0
                @test opr[:, :] == opr_s
                @test isa(opr_s, SparseMatrixCSC)
            end

            let opr_d = Matrix(opr)
                @test opr_d == H0
                @test isa(opr_d, Matrix)
            end

            for c! in [copy!, copy_serial!, copy_parallel!]
                opr_d2 = rand(Int, (16, 16))
                c!(opr_d2, opr)
                @test opr_d2 == H0
            end
            
            for i in 1:dim
                @test get_row(opr, i) == H0[i, :]
                @test get_column(opr, i) == H0[:, i]
                for j in 1:dim
                    @test get_element(opr, i, j) == H0[i,j]
                    @test opr[i, j] == H0[i,j]
                end
                
                @test get_row(opr, i) != get_column(opr, i) # all rows and columns are different
                @test get_row(opr, i) == opr[i, :]
                @test get_column(opr, i) == opr[:, i]
            end
            @test_throws BoundsError get_row_iterator(opr, 0)
            @test_throws BoundsError get_row_iterator(opr, dim+1)
            @test_throws BoundsError get_column_iterator(opr, 0)
            @test_throws BoundsError get_column_iterator(opr, dim+1)
            @test_throws BoundsError get_row(opr, 0)
            @test_throws BoundsError get_row(opr, dim+1)
            @test_throws BoundsError get_column(opr, 0)
            @test_throws BoundsError get_column(opr, dim+1)
            @test_throws BoundsError get_element(opr, 0, 1)
            @test_throws BoundsError get_element(opr, dim+1, 1)
            @test_throws BoundsError get_element(opr, 1, 0)
            @test_throws BoundsError get_element(opr, 1, dim+1)
            @test_throws BoundsError opr[0, 1]
            @test_throws BoundsError opr[dim+1, 1]
            @test_throws BoundsError opr[1, 0]
            @test_throws BoundsError opr[1, dim+1]
        end # testset iterator
        
        @testset "apply" begin # complete space
            hsr_0 = represent(hs)
            dim = dimension(hsr_0)
            
            @testset "type" begin
                opr_x = represent(hsr_0, σ[2, :x])
                
                @test typeof(opr_x * rand(Int, dim)) === Vector{Int}
                @test typeof(opr_x * rand(Float64, dim)) === Vector{Float64}
                @test typeof(opr_x * rand(ComplexF64, dim)) === Vector{ComplexF64}
                
                opr_y = represent(hsr_0, σ[2, :y]) # operator has scalartype Complex{Int}
                @test typeof(opr_y * rand(Int, dim)) === Vector{Complex{Int}}
                @test typeof(opr_y * rand(Float64, dim)) === Vector{ComplexF64}
                @test typeof(opr_y * rand(ComplexF64, dim)) === Vector{ComplexF64}
            end
            
            @testset "apply!" begin
                σ₊ = [0 1; 0 0]
                σ₀ = [1 0; 0 1]
                
                op_dense = kron(σ₀, σ₀, σ₊, σ₀)
                state = rand(ComplexF64, dim)
                opr = represent(hsr_0, σ[2, :+])
                
                for APP! in [apply!, apply_serial!, apply_parallel!]
                    # operator * columnvector
                    let
                        out0 = op_dense * state
                        out1 = zeros(ComplexF64, dim)
                        APP!(out1, opr, state)
                        out2 = opr * state
                        @test isapprox(out0, out1; atol=1E-6)
                        @test isapprox(out0, out2; atol=1E-6)
                        
                        # add to the previous (do not overwrite)
                        APP!(out1, opr, state)
                        @test !isapprox(out0, out1; atol=1E-6)
                    end

                    # operator * matrix (columns are vectors)
                    let
                        state2 = rand(ComplexF64, dim)
                        statem = hcat(state, state2)
                        outm0 = op_dense * statem
                        outm1 = zeros(ComplexF64, (dim, 2))
                        outm2 = zeros(ComplexF64, (dim, 2))
                        outm3 = opr * statem

                        APP!(outm1, opr, statem)
                        APP!(view(outm2, :, 1), opr, state)
                        APP!(view(outm2, :, 2), opr, state2)
                        @test isapprox(outm1, outm0; atol=1E-6)
                        @test isapprox(outm2, outm0; atol=1E-6)
                        @test isapprox(outm3, outm0; atol=1E-6)
                    end

                    # rowvector * operator
                    let
                        out0 = transpose( transpose(state) * op_dense )
                        out1 = zeros(ComplexF64, dim)
                        APP!(out1, state, opr)
                        out2 = state * opr
                        @test isapprox(out0, out1; atol=1E-6)
                        @test isapprox(out0, out2; atol=1E-6)
                        
                        # add to the previous (do not overwrite)
                        APP!(out1, state, opr)
                        @test !isapprox(out0, out1; atol=1E-6)
                    end

                    # matrix (rows are vectors) * operator
                    let
                        state2 = rand(ComplexF64, dim)
                        statem = transpose(hcat(state, state2))
                        outm0 = statem * op_dense
                        outm1 = zeros(ComplexF64, (2, dim))
                        outm2 = zeros(ComplexF64, (2, dim))
                        outm3 = statem * opr

                        APP!(outm1, statem, opr)
                        APP!(view(outm2, 1, :), state, opr)
                        APP!(view(outm2, 2, :), state2, opr)
                        @test isapprox(outm1, outm0; atol=1E-6)
                        @test isapprox(outm2, outm0; atol=1E-6)
                        @test isapprox(outm3, outm0; atol=1E-6)
                    end

                    # errors
                    let out1 = zeros(ComplexF64, dim),
                        state_long = rand(ComplexF64, dim+1)
                        @test_throws DimensionMismatch APP!(out1, state_long, opr)
                        @test_throws DimensionMismatch APP!(out1, opr, state_long)
                    end
                    let out_long = rand(ComplexF64, dim+1)
                        @test_throws DimensionMismatch APP!(out_long, state, opr)
                        @test_throws DimensionMismatch APP!(out_long, opr, state)
                    end
                    let
                        @test_throws DimensionMismatch APP!(zeros(ComplexF64, dim+1, 2), opr, zeros(ComplexF64, dim, 2))
                        @test_throws DimensionMismatch APP!(zeros(ComplexF64, dim, 2), opr, zeros(ComplexF64, dim+1, 2))
                        @test_throws DimensionMismatch APP!(zeros(ComplexF64, dim, 2), opr, zeros(ComplexF64, dim, 3))

                        @test_throws DimensionMismatch APP!(zeros(ComplexF64, 2, dim+1), zeros(ComplexF64, 2, dim), opr)
                        @test_throws DimensionMismatch APP!(zeros(ComplexF64, 2, dim), zeros(ComplexF64, 2, dim+1), opr)
                        @test_throws DimensionMismatch APP!(zeros(ComplexF64, 2, dim), zeros(ComplexF64, 3, dim), opr)
                    end
                end
            end
            
            @testset "mul!" begin
                opr = represent(hsr_0, σ[2, :x])
                vec_in = collect(1:dim) * 0.1
                
                let vec_out0, vec_out1
                    vec_out0 = zeros(Float64, dim)
                    vec_out1 = collect(1:dim) * 10.0
                    
                    apply!(vec_out0, opr, vec_in)
                    apply!(vec_out1, opr, vec_in)
                    
                    @test !isapprox(vec_out0, vec_out1; atol=1E-6)
                end
                
                let vec_out0 = zeros(Float64, dim),
                    vec_out1 = collect(1:dim) * 10.0,
                    mat_in = hcat(vec_in, 2*vec_in),
                    mat_out0 = zeros(Float64, (dim, 2)),
                    mat_out1 = ones(Float64, (dim, 2))
                    
                    mul!(vec_out0, opr, vec_in)
                    mul!(vec_out1, opr, vec_in)                    
                    @test isapprox(vec_out0, vec_out1; atol=1E-6)

                    mul!(mat_out0, opr, mat_in)
                    mul!(mat_out1, opr, mat_in)                  
                    @test isapprox(mat_out0, mat_out1; atol=1E-6)

                    @test isapprox(mat_out0, hcat(vec_out0, 2*vec_out0); atol=1E-6)

                    @test isapprox(vec_out0, opr * vec_in; atol=1E-6)
                    @test isapprox(mat_out0, opr * mat_in; atol=1E-6)
                    @test isapprox(transpose(mat_out0), transpose(mat_in) * opr; atol=1E-6)

                    mat_in2 = transpose(mat_in)
                    mat_out2 = zeros(Float64, (2, dim))
                    mat_out3 = ones(Float64, (2, dim))
                    mul!(mat_out2, mat_in2, opr)
                    mul!(mat_out3, mat_in2, opr)
                    @test isapprox(mat_out2, mat_out3; atol=1E-6)
                    @test isapprox(mat_out2, mat_in2 * Matrix(opr); atol=1E-6)
                end
            end
            @testset "mul! (five arguments)" begin
                opr = represent(hsr_0, σ[2, :x] * σ[3, :x] + σ[1, :y] * σ[4, :y] + σ[1, :z])
                mat = Matrix(opr)
                α, β = 0.3 - 0.7im, -1.1 + 0.2im
                vec_in = [cos(i) + sin(2i) * im for i in 1:dim]
                mat_in = [cos(i * j) + sin(i + j) * im for i in 1:dim, j in 1:3]
                row_in = [sin(i * j) + cos(i - j) * im for i in 1:3, j in 1:dim]
                vec_y = [1.0 / i + i * im for i in 1:dim]
                mat_y = [1.0 / (i + j) - j * im for i in 1:dim, j in 1:3]
                row_y = [1.0 / (i + j) - i * im for i in 1:3, j in 1:dim]

                for (a, b) in [(α, β), (α, 1), (1, β), (α, 0), (0, β), (1, 1), (true, false), (2, 3.0)]
                    let y = copy(vec_y)
                        @test mul!(y, opr, vec_in, a, b) === y
                        @test isapprox(y, mat * vec_in * a + vec_y * b; atol=1E-10)
                    end
                    let y = copy(mat_y)
                        @test mul!(y, opr, mat_in, a, b) === y
                        @test isapprox(y, mat * mat_in * a + mat_y * b; atol=1E-10)
                    end
                    let y = copy(row_y)
                        @test mul!(y, row_in, opr, a, b) === y
                        @test isapprox(y, row_in * mat * a + row_y * b; atol=1E-10)
                    end
                end

                # when β is zero, the initial content of the output is not read
                let y = fill(NaN + NaN * im, dim)
                    mul!(y, opr, vec_in, α, 0)
                    @test isapprox(y, mat * vec_in * α; atol=1E-10)
                    fill!(y, NaN)
                    mul!(y, opr, vec_in, α, false)
                    @test isapprox(y, mat * vec_in * α; atol=1E-10)
                end
                let y = fill(NaN + NaN * im, (dim, 3))
                    mul!(y, opr, mat_in, α, 0.0)
                    @test isapprox(y, mat * mat_in * α; atol=1E-10)
                end
                let y = fill(NaN + NaN * im, (3, dim))
                    mul!(y, row_in, opr, α, 0.0)
                    @test isapprox(y, row_in * mat * α; atol=1E-10)
                end

                @test_throws DimensionMismatch mul!(zeros(ComplexF64, dim + 1), opr, vec_in, α, β)
                @test_throws DimensionMismatch mul!(zeros(ComplexF64, dim), opr, zeros(dim + 1), α, β)
                @test_throws DimensionMismatch mul!(zeros(ComplexF64, (dim, 2)), opr, mat_in, α, β)
                @test_throws DimensionMismatch mul!(zeros(ComplexF64, (dim + 1, 3)), opr, mat_in, α, β)
                @test_throws DimensionMismatch mul!(zeros(ComplexF64, (2, dim)), row_in, opr, α, β)
                @test_throws DimensionMismatch mul!(zeros(ComplexF64, (3, dim + 1)), row_in, opr, α, β)

                # structured matrices of LinearAlgebra, and another operator representation
                opr2 = represent(hsr_0, σ[1, :x] * σ[2, :x] + σ[3, :z] * σ[4, :z])
                mat2 = Matrix(opr2)
                sq_y = [1.0 / (i + j) - j * im for i in 1:dim, j in 1:dim]
                dense = [cos(i * j) + sin(i + j) * im for i in 1:dim, j in 1:dim]
                others = Any[
                    (opr2, mat2),
                    [(f(dense), Matrix(f(dense))) for f in (
                        Diagonal, UpperTriangular, LowerTriangular,
                        UnitUpperTriangular, UnitLowerTriangular, m -> Bidiagonal(m, :U),
                        Tridiagonal, m -> SymTridiagonal(m + transpose(m)),
                    )]...
                ]
                for (other, other_mat) in others
                    let y = copy(sq_y)
                        @test mul!(y, opr, other, α, β) === y
                        @test isapprox(y, mat * other_mat * α + sq_y * β; atol=1E-10)
                    end
                    let y = copy(sq_y)
                        @test mul!(y, other, opr, α, β) === y
                        @test isapprox(y, other_mat * mat * α + sq_y * β; atol=1E-10)
                    end
                    let y = fill(NaN + NaN * im, (dim, dim))
                        @test mul!(y, opr, other) === y
                        @test isapprox(y, mat * other_mat; atol=1E-10)
                    end
                    let y = fill(NaN + NaN * im, (dim, dim))
                        @test mul!(y, other, opr) === y
                        @test isapprox(y, other_mat * mat; atol=1E-10)
                    end
                end
                # row vector times operator representation
                let y = vec_in' * opr
                    @test isa(y, Adjoint)
                    @test isapprox(y, vec_in' * mat; atol=1E-10)
                    @test isapprox(y * vec_in, vec_in' * mat * vec_in; atol=1E-10)
                end
                let y = transpose(vec_in) * opr
                    @test isa(y, Transpose)
                    @test isapprox(y, transpose(vec_in) * mat; atol=1E-10)
                end
                @test_throws DimensionMismatch zeros(dim + 1)' * opr
                @test_throws DimensionMismatch transpose(zeros(dim + 1)) * opr
                let y = copy(sq_y)
                    @test apply!(y, opr, opr2) === y
                    @test isapprox(y, sq_y + mat * mat2; atol=1E-10)
                end
                let y = copy(sq_y)
                    @test apply_serial!(y, opr, opr2) === y
                    @test isapprox(y, sq_y + mat * mat2; atol=1E-10)
                end
                let y = copy(sq_y)
                    @test apply_parallel!(y, opr, opr2) === y
                    @test isapprox(y, sq_y + mat * mat2; atol=1E-10)
                end
            end
            # TODO(kyungminlee): Check for bounds error with range.
            
            @testset "error" begin
                hsr_small = represent(hs, [0])
                opr = represent(hsr_small, σ[2, :x])
                dim_small = dimension(hsr_small)
                state = 2im*ones(ComplexF64, dim_small)
                
                out1 = zeros(ComplexF64, dim_small)
                tol = Base.rtoldefault(Float64)
                
                for APP! in [apply!, apply_serial!, apply_parallel!]
                    out1[:] .= zero(ComplexF64)
                    e1, e2 = APP!(out1, opr, state)
                    @test all(isapprox.(out1, 0; atol=tol))
                    
                    e1, e2 = APP!(out1, state, opr)
                    @test all(isapprox.(out1, 0; atol=tol))
                end
            end
            
        end
        
    end # testset spin half
end # testset OperatorRepresentation
