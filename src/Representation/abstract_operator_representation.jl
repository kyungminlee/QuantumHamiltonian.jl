export AbstractOperatorRepresentation
export scalartype, bintype
export spacetype, operatortype, get_space, get_operator
export dimension, bitwidth
export simplify
export sparse_serial, sparse_parallel
export apply!, apply_serial!, apply_parallel!
export copy_serial!, copy_parallel!
export get_row, get_column


"""
    AbstractOperatorRepresentation{S} <: AbstractMatrix{S}

Abstract type for the representation of an operator in a Hilbert space representation,
with matrix elements of type `S`.
The matrix elements are not stored, but computed on demand from the operator.
Subtypes implement `get_space`, `get_operator`, [`get_row_iterator`](@ref) and
[`get_column_iterator`](@ref); `getindex`, `*`, `mul!`, [`apply!`](@ref), `sparse` and `Matrix`
are built on them.
"""
abstract type AbstractOperatorRepresentation{S} <: AbstractMatrix{S} end


## typetraits

Base.valtype(::Type{<:AbstractOperatorRepresentation{T}}) where T = T
Base.valtype(::AbstractOperatorRepresentation{T}) where T = T

scalartype(::Type{<:AbstractOperatorRepresentation{T}}) where T = T
scalartype(::AbstractOperatorRepresentation{T}) where T = T

bintype(lhs::Type{<:AbstractOperatorRepresentation}) = bintype(spacetype(lhs))
bintype(lhs::AbstractOperatorRepresentation) = bintype(typeof(lhs))


# a subclass of AbstractOperatorRepresentation should implement
# spacetype, operatortype, and get_space.
"""
    spacetype(x::AbstractOperatorRepresentation)
    spacetype(x::Type{T}) where {T<:AbstractOperatorRepresentation}

Return the type of the Hilbert space representation on which the operator representation is defined.
Subclass of AbstractOperatorRepresentation must define this method.
"""
function spacetype end


"""
    operatortype(x::AbstractOperatorRepresentation)

Return the type of the operator of the operator representation.
Subclass of AbstractOperatorRepresentation must define this method.
"""
function operatortype end


"""
    get_space(x::AbstractOperatorRepresentation)

Return the Hilbert Space representation on which the operator representation is defined.
Subclass of AbstractOperatorRepresentation must define this method.
"""
function get_space end

"""
    get_operator(x::AbstractOperatorRepresentation)

Return the operator of the operator representation.
Subclass of AbstractOperatorRepresentation must define this method.
"""
function get_operator end


spacetype(lhs::AbstractOperatorRepresentation{T}) where T = spacetype(typeof(lhs))::Type{<:AbstractHilbertSpaceRepresentation}
operatortype(lhs::AbstractOperatorRepresentation{T}) where T = operatortype(typeof(lhs))::Type{<:AbstractOperator}


dimension(lhs::AbstractOperatorRepresentation{S}) where S = dimension(get_space(lhs))
bitwidth(lhs::AbstractOperatorRepresentation{S}) where S = bitwidth(get_space(lhs))


function Base.size(arg::AbstractOperatorRepresentation)::Tuple{Int, Int}
    dim = dimension(get_space(arg))
    return (dim, dim)
end

function Base.size(arg::AbstractOperatorRepresentation, i::Integer)
    dim = dimension(get_space(arg))
    if 1 <= i <= 2
        return dim
    else
        throw(BoundsError((dim, dim), i))
    end    
end

function Base.:(==)(
    lhs::AbstractOperatorRepresentation,
    rhs::AbstractOperatorRepresentation
)
    return ((get_space(lhs) == get_space(rhs)) && (get_operator(lhs) == get_operator(rhs)))
end


for uniop in [:+, :-]
    @eval begin
        function Base.$uniop(lhs::AbstractOperatorRepresentation)
            return represent(get_space(lhs), ($uniop)(lhs.operator))
        end
    end
end

for binop in [:+, :-, :*]
    @eval begin
        function Base.$binop(
            lhs::AbstractOperatorRepresentation,
            rhs::AbstractOperatorRepresentation
        )
            @boundscheck if (get_space(lhs) != get_space(rhs))
                throw(ArgumentError("The two OperatorRepresentation's do not have the same HilbertSpaceRepresentation"))
            end
            return represent(get_space(lhs), ($binop)(lhs.operator, rhs.operator))
        end
    end
end

function Base.:(*)(lhs::AbstractOperatorRepresentation, rhs::Number)
    return represent(get_space(lhs), lhs.operator * rhs)
end

function Base.:(*)(lhs::Number, rhs::AbstractOperatorRepresentation)
    return represent(get_space(rhs), lhs * rhs.operator)
end

function Base.:(/)(lhs::AbstractOperatorRepresentation, rhs::Number)
    return represent(get_space(lhs), lhs.operator / rhs)
end

function Base.:(\)(lhs::Number, rhs::AbstractOperatorRepresentation)
    return represent(get_space(rhs), lhs \ rhs.operator)
end

function Base.:(//)(lhs::AbstractOperatorRepresentation, rhs::Union{Real, Complex})
    return represent(get_space(lhs), lhs.operator // rhs)
end


function simplify(arg::AbstractOperatorRepresentation)
    return represent(get_space(arg), simplify(arg.operator))
end

function canonicalize(arg::AbstractOperatorRepresentation; kwargs...)
    return represent(get_space(arg), canonicalize(arg.operator; kwargs...))
end


function LinearAlgebra.ishermitian(arg::AbstractOperatorRepresentation)
    return LinearAlgebra.ishermitian(arg.operator)
end


function LinearAlgebra.mul!(
    out::AbstractVector{S},
    opr::AbstractOperatorRepresentation,
    state::AbstractVector,
) where {S<:Number}
    fill!(out, zero(S))
    apply!(out, opr, state)
    return out
end


function LinearAlgebra.mul!(
    C::AbstractMatrix{S},
    A::AbstractOperatorRepresentation,
    B::AbstractMatrix,
) where {S<:Number}
    fill!(C, zero(S))
    apply!(C, A, B)
    return C
end


function LinearAlgebra.mul!(
    C::AbstractMatrix{S},
    A::AbstractMatrix,
    B::AbstractOperatorRepresentation,
) where {S<:Number}
    fill!(C, zero(S))
    apply!(C, A, B)
    return C
end


# Lazily scaled array, used by the five-argument `mul!` to reuse `apply!`.
struct ScaledArrayView{T, N, A<:AbstractArray, C<:Number} <: AbstractArray{T, N}
    parent::A
    scale::C
    function ScaledArrayView(parent::AbstractArray{S, N}, scale::Number) where {S, N}
        T = promote_type(S, typeof(scale))
        return new{T, N, typeof(parent), typeof(scale)}(parent, scale)
    end
end

Base.size(arg::ScaledArrayView) = size(arg.parent)
Base.@propagate_inbounds Base.getindex(arg::ScaledArrayView, i::Int...) = arg.parent[i...] * arg.scale


# out = out * β, without reading `out` when β is zero
function _scale_output!(out::AbstractArray{S}, β::Number) where {S}
    if iszero(β)
        fill!(out, zero(S))
    elseif !isone(β)
        LinearAlgebra.rmul!(out, β)
    end
    return out
end


"""
    mul!(y, A, x, α, β)

Perform `y = A * x * α + y * β` in place and return `y`, where one of `A` and `x` is an
`AbstractOperatorRepresentation` and the other is a vector or a matrix.
The product is computed matrix-free with [`apply!`](@ref), i.e. without constructing a
matrix out of the operator representation.
When `β` is zero, the initial content of `y` is not used.
`y` must not alias the other array.
"""
function LinearAlgebra.mul!(
    out::AbstractVector{S},
    opr::AbstractOperatorRepresentation,
    state::AbstractVector,
    α::Number,
    β::Number,
) where {S<:Number}
    nrows, ncols = size(opr)
    if length(out) != nrows
        throw(DimensionMismatch("out has length $(length(out)) != dimension $(nrows)"))
    elseif length(state) != ncols
        throw(DimensionMismatch("state has length $(length(state)) != dimension $(ncols)"))
    end
    _scale_output!(out, β)
    iszero(α) && return out
    apply!(out, opr, isone(α) ? state : ScaledArrayView(state, α))
    return out
end


function LinearAlgebra.mul!(
    C::AbstractMatrix{S},
    A::AbstractOperatorRepresentation,
    B::AbstractMatrix,
    α::Number,
    β::Number,
) where {S<:Number}
    return _mul_opr_mat!(C, A, B, α, β)
end


function LinearAlgebra.mul!(
    C::AbstractMatrix{S},
    A::AbstractMatrix,
    B::AbstractOperatorRepresentation,
    α::Number,
    β::Number,
) where {S<:Number}
    return _mul_mat_opr!(C, A, B, α, β)
end


# Product of two operator representations: the left one is applied matrix-free
# to the sparse matrix of the right one.
function LinearAlgebra.mul!(
    C::AbstractMatrix{S},
    A::AbstractOperatorRepresentation,
    B::AbstractOperatorRepresentation,
    α::Number,
    β::Number,
) where {S<:Number}
    return _mul_opr_mat!(C, A, SparseArrays.sparse(B), α, β)
end


function LinearAlgebra.mul!(
    C::AbstractMatrix{S},
    A::AbstractOperatorRepresentation,
    B::AbstractOperatorRepresentation,
) where {S<:Number}
    return _mul_opr_mat!(C, A, SparseArrays.sparse(B), true, false)
end


# The structured matrices of LinearAlgebra have `mul!` methods of their own,
# which are ambiguous with the ones above.
for M in (
    :(LinearAlgebra.AbstractTriangular),
    :(Union{LinearAlgebra.Bidiagonal, LinearAlgebra.Diagonal, LinearAlgebra.SymTridiagonal, LinearAlgebra.Tridiagonal}),
)
    @eval begin
        function LinearAlgebra.mul!(
            C::AbstractMatrix{S},
            A::AbstractOperatorRepresentation,
            B::$M,
            α::Number,
            β::Number,
        ) where {S<:Number}
            return _mul_opr_mat!(C, A, B, α, β)
        end

        function LinearAlgebra.mul!(
            C::AbstractMatrix{S},
            A::$M,
            B::AbstractOperatorRepresentation,
            α::Number,
            β::Number,
        ) where {S<:Number}
            return _mul_mat_opr!(C, A, B, α, β)
        end

        function LinearAlgebra.mul!(
            C::AbstractMatrix{S},
            A::AbstractOperatorRepresentation,
            B::$M,
        ) where {S<:Number}
            return _mul_opr_mat!(C, A, B, true, false)
        end

        function LinearAlgebra.mul!(
            C::AbstractMatrix{S},
            A::$M,
            B::AbstractOperatorRepresentation,
        ) where {S<:Number}
            return _mul_mat_opr!(C, A, B, true, false)
        end
    end
end


function _mul_opr_mat!(
    C::AbstractMatrix,
    A::AbstractOperatorRepresentation,
    B::AbstractMatrix,
    α::Number,
    β::Number,
)
    nrows, ncols = size(A)
    if size(C, 1) != nrows
        throw(DimensionMismatch("C has $(size(C, 1)) rows != dimension $(nrows)"))
    elseif size(B, 1) != ncols
        throw(DimensionMismatch("B has $(size(B, 1)) rows != dimension $(ncols)"))
    elseif size(B, 2) != size(C, 2)
        throw(DimensionMismatch("B has $(size(B, 2)) columns != C has $(size(C, 2)) columns"))
    end
    _scale_output!(C, β)
    iszero(α) && return C
    apply!(C, A, isone(α) ? B : ScaledArrayView(B, α))
    return C
end


function _mul_mat_opr!(
    C::AbstractMatrix,
    A::AbstractMatrix,
    B::AbstractOperatorRepresentation,
    α::Number,
    β::Number,
)
    nrows, ncols = size(B)
    if size(C, 2) != ncols
        throw(DimensionMismatch("C has $(size(C, 2)) columns != dimension $(ncols)"))
    elseif size(A, 2) != nrows
        throw(DimensionMismatch("A has $(size(A, 2)) columns != dimension $(nrows)"))
    elseif size(A, 1) != size(C, 1)
        throw(DimensionMismatch("A has $(size(A, 1)) rows != C has $(size(C, 1)) rows"))
    end
    _scale_output!(C, β)
    iszero(α) && return C
    apply!(C, isone(α) ? A : ScaledArrayView(A, α), B)
    return C
end


function Base.:(*)(A::AbstractOperatorRepresentation{S}, B::AbstractVector{T}) where {S, T}
    size(A, 2) == length(B) || throw(DimensionMismatch("A has size $(size(A)) and B has size $(size(B))"))
    U = promote_type(S, T)
    C = zeros(U, size(A, 1))
    apply!(C, A, B)
    return C
end


function Base.:(*)(A::AbstractOperatorRepresentation{S}, B::AbstractMatrix{T}) where {S, T}
    size(A, 2) == size(B, 1) || throw(DimensionMismatch("A has size $(size(A)) and B has size $(size(B))"))
    U = promote_type(S, T)
    C = zeros(U, (size(A, 1), size(B, 2)))
    apply!(C, A, B)
    return C
end


function Base.:(*)(A::AbstractVector{T}, B::AbstractOperatorRepresentation{S}) where {S, T}
    length(A) == size(B, 1) || throw(DimensionMismatch("A has size $(size(A)) and B has size $(size(B))"))
    U = promote_type(S, T)
    C = zeros(U, size(B, 2))
    apply!(C, A, B)
    return C
end


# C(i, k) = A(i, j) * B(j, k) 
# C(:, k) = A(:, :) * B(:, k)
# C(i, :) = A(i, :) * B(:, :)
function Base.:(*)(A::AbstractMatrix{T}, B::AbstractOperatorRepresentation{S}) where {S, T}
    size(A, 2) == size(B, 1) || throw(DimensionMismatch("A has size $(size(A)) and B has size $(size(B))"))
    U = promote_type(S, T)
    C = zeros(U, (size(A, 1), size(B, 2)))
    apply!(C, A, B)
    return C
end


# Row vectors: `LinearAlgebra` has methods for these with any matrix on the right,
# which are ambiguous with the one above. As there, the result is a row vector.
function Base.:(*)(
    A::LinearAlgebra.Adjoint{T, <:AbstractVector},
    B::AbstractOperatorRepresentation{S}
) where {S, T}
    size(A, 2) == size(B, 1) || throw(DimensionMismatch("A has size $(size(A)) and B has size $(size(B))"))
    C = zeros(promote_type(S, T), (1, size(B, 2)))
    apply!(C, A, B)
    return adjoint(conj!(vec(C)))
end

function Base.:(*)(
    A::LinearAlgebra.Transpose{T, <:AbstractVector},
    B::AbstractOperatorRepresentation{S}
) where {S, T}
    size(A, 2) == size(B, 1) || throw(DimensionMismatch("A has size $(size(A)) and B has size $(size(B))"))
    C = zeros(promote_type(S, T), (1, size(B, 2)))
    apply!(C, A, B)
    return transpose(vec(C))
end


function Base.Matrix(opr::AbstractOperatorRepresentation{S}) where S
    m, n = size(opr)
    out = Matrix{S}(undef, (m, n))
    copy!(out, opr)
    return out
end


function Base.copy!(out::AbstractMatrix, opr::AbstractOperatorRepresentation{S}) where S
    f! = Threads.nthreads() == 1 ? copy_serial! : copy_parallel!
    return f!(out, opr)
end


"""
    copy_serial!(out, opr)

Overwrite the matrix `out` with the matrix elements of the operator representation `opr`,
using a single thread, and return `out`.
Matrix elements that leave the represented space are dropped.
`copy!(out, opr)` calls this function when Julia runs with one thread.
"""
function copy_serial!(out::AbstractMatrix{T}, opr::AbstractOperatorRepresentation) where T
    fill!(out, zero(T))
    m, n = size(opr)
    for irow in 1:m
        for (icol, ampl) in get_row_iterator(opr, irow)
            if 1 <= icol <= n
                out[irow, icol] += ampl
            end
        end
    end
    return out
end


"""
    copy_parallel!(out, opr)

Overwrite the matrix `out` with the matrix elements of the operator representation `opr`,
filling the rows with multiple threads, and return `out`.
Matrix elements that leave the represented space are dropped.
`copy!(out, opr)` calls this function when Julia runs with more than one thread.
"""
function copy_parallel!(out::AbstractMatrix{T}, opr::AbstractOperatorRepresentation) where T
    fill!(out, zero(T))
    m, n = size(opr)
    Threads.@threads for irow in 1:m
        for (icol, ampl) in get_row_iterator(opr, irow)
            if 1 <= icol <= n
                out[irow, icol] += ampl
            end
        end
    end
    return out
end


import SparseArrays
function SparseArrays.sparse(
    opr::AbstractOperatorRepresentation{S};
    tol::Real=Base.rtoldefault(real(S))
) where S
    sp = Threads.nthreads() == 1 ? sparse_serial : sparse_parallel
    return sp(opr; tol=tol)
end


"""
    sparse_serial(opr; tol=Base.rtoldefault(real(S)))

Return the operator representation `opr` as a `SparseMatrixCSC{S, Int}`, built column by
column with a single thread.
Elements whose magnitude is no greater than `tol` are not stored, and elements that leave
the represented space are dropped.
`sparse(opr)` calls this function when Julia runs with one thread.
"""
function sparse_serial(
    opr::AbstractOperatorRepresentation{S};
    tol::Real=Base.rtoldefault(real(S))
) where S
    m, n = size(opr)
    colptr = zeros(Int, n+1)
    rowval = Int[]
    nzval = S[]

    colptr[1] = 1
    for icol in 1:n
        colvec = Dict{Int, S}()
        for (irow, ampl) in get_column_iterator(opr, icol)
            if 1 <= irow <= m
                colvec[irow] = get(colvec, irow, zero(S)) + ampl
            end
        end
        choptol!(colvec, tol)
        colptr[icol+1] = colptr[icol] + length(colvec)
        sorted_items = sort(collect(colvec), by = item -> item[1])
        append!(rowval, irow for (irow, ampl) in sorted_items)
        append!(nzval, ampl for (irow, ampl) in sorted_items)
    end
    return SparseMatrixCSC{S, Int}(m, n, colptr, rowval, nzval)
end


"""
    sparse_parallel(opr; tol=Base.rtoldefault(real(S)))

Return the operator representation `opr` as a `SparseMatrixCSC{S, Int}`, building the columns
with multiple threads. The result equals that of [`sparse_serial`](@ref).
`sparse(opr)` calls this function when Julia runs with more than one thread.
"""
function sparse_parallel(
    opr::AbstractOperatorRepresentation{S};
    tol::Real=Base.rtoldefault(real(S))
) where S
    m, n = size(opr)

    colsize = zeros(Int, n)

    nblocks = Threads.nthreads()
    block_ranges = splitrange(1:n, nblocks) # guaranteed to be ordered

    local_rowval = Vector{Int}[Int[] for i in 1:nblocks]
    local_nzval = Vector{S}[S[] for i in 1:nblocks]

    Threads.@threads for iblock in 1:nblocks
        subrange = block_ranges[iblock]
        for icol in subrange
            colvec = Dict{Int, S}()
            for (irow, ampl) in get_column_iterator(opr, icol)
                if 1 <= irow <= m
                    colvec[irow] = get(colvec, irow, zero(S)) + ampl
                end
            end
            choptol!(colvec, tol)
            sorted_items = sort(collect(colvec), by=item->item[1])
            colsize[icol] = length(sorted_items)
            append!(local_rowval[iblock], irow for (irow, ampl) in sorted_items)
            append!(local_nzval[iblock], ampl for (irow, ampl) in sorted_items)
        end
    end

    colptr = cumsum(Int[1, colsize...])
    rowval = vcat(local_rowval...)
    nzval = vcat(local_nzval...)
    return SparseMatrixCSC{S, Int}(m, n, colptr, rowval, nzval)
end


"""
    get_row(opr, irow; tol=Base.rtoldefault(real(S)))

Return row `irow` of the operator representation `opr` as a `SparseVector`.
Elements whose magnitude is no greater than `tol` are not stored, and elements that leave
the represented space are dropped. `opr[irow, :]` is the same.
"""
function get_row(
    opr::AbstractOperatorRepresentation{S},
    irow::Integer;
    tol::Real=Base.rtoldefault(real(S))
) where S
    Z = zero(S)
    dim = size(opr, 2)
    items = Dict{Int, S}()
    for (icol, val) in get_row_iterator(opr, irow)
        if 1 <= icol <= dim
            items[icol] = get(items, icol, Z) + val
        end
    end
    choptol!(items, tol)
    return sparsevec(items, dim)
end


"""
    get_column(opr, icol; tol=Base.rtoldefault(real(S)))

Return column `icol` of the operator representation `opr` as a `SparseVector`.
Elements whose magnitude is no greater than `tol` are not stored, and elements that leave
the represented space are dropped. `opr[:, icol]` is the same.
"""
function get_column(
    opr::AbstractOperatorRepresentation{S},
    icol::Integer;
    tol::Real=Base.rtoldefault(real(S))
) where S
    Z = zero(S)
    dim = size(opr, 1)
    items = Dict{Int, S}()
    for (irow, val) in get_column_iterator(opr, icol)
        if 1 <= irow <= dim
            items[irow] = get(items, irow, Z) + val
        end
    end
    choptol!(items, tol)
    return sparsevec(items, dim)
end


@inline function Base.getindex(oprep::AbstractOperatorRepresentation, ::Colon, icol::Integer)
    return get_column(oprep, icol)
end

@inline function Base.getindex(oprep::AbstractOperatorRepresentation, irow::Integer, ::Colon)
    return get_row(oprep, irow)
end

@inline function Base.getindex(oprep::AbstractOperatorRepresentation, ::Colon, ::Colon)
    return sparse(oprep)
end

@inline function Base.getindex(oprep::AbstractOperatorRepresentation, irow::Integer, icol::Integer)
    return get_element(oprep, irow, icol)
end


"""
    apply!(out, opr, state)

Perform `out += opr * state`. Apply the operator representation `opr` to the
column vector `state` and *add* it to the column vector `out`.
Return `out`.
Call [`apply_serial!`](@ref) if `Threads.nthreads() == 1`, and [`apply_parallel!`](@ref) otherwise.
"""
function apply!(
    out::AbstractArray,
    opr::AbstractOperatorRepresentation,
    state::AbstractArray
)
    a! = Threads.nthreads() == 1 ? apply_serial! : apply_parallel!
    return a!(out, opr, state)
end


"""
    apply!(out, state, opr)

Perform `out += state * opr`. Apply the operator representation `opr` to the
row vector `state` and *add* it to the row vector `out`.
Return `out`.
Call [`apply_serial!`](@ref) if `Threads.nthreads() == 1`, and [`apply_parallel!`](@ref) otherwise.
"""
function apply!(
    out::AbstractArray,
    state::AbstractArray,
    opr::AbstractOperatorRepresentation
)
    a! = Threads.nthreads() == 1 ? apply_serial! : apply_parallel!
    return a!(out, state, opr)
end


# Product of two operator representations: the left one is applied matrix-free
# to the sparse matrix of the right one.
function apply!(
    out::AbstractArray,
    lhs::AbstractOperatorRepresentation,
    rhs::AbstractOperatorRepresentation
)
    return apply!(out, lhs, SparseArrays.sparse(rhs))
end

function apply_serial!(
    out::AbstractMatrix,
    lhs::AbstractOperatorRepresentation,
    rhs::AbstractOperatorRepresentation
)
    return apply_serial!(out, lhs, SparseArrays.sparse(rhs))
end

function apply_parallel!(
    out::AbstractMatrix,
    lhs::AbstractOperatorRepresentation,
    rhs::AbstractOperatorRepresentation
)
    return apply_parallel!(out, lhs, SparseArrays.sparse(rhs))
end


# 1/4. V = O * V

"""
    apply_serial!(out, opr, state)

Perform `out += opr * state`. Apply the operator representation `opr` to the
column vector `state` and *add* it to the column vector `out`.
Single-threaded version.
"""
function apply_serial!(
    out::AbstractVector,
    opr::AbstractOperatorRepresentation{S},
    state::AbstractVector
) where {S}
    # w_r += sum_r  A_rc v_c
    nrows, ncols = size(opr)
    if length(out) != nrows
        throw(DimensionMismatch("out has length $(length(out)) != dimension $(nrows)"))
    elseif length(state) != ncols
        throw(DimensionMismatch("state has length $(length(state)) != dimension $(ncols)"))
    end
    for irow in 1:nrows
        for (icol::Int, amplitude::S) in get_row_iterator(opr, irow)
            if 1 <= icol <= ncols
                @inbounds out[irow] += amplitude * state[icol]
            end
        end
    end
    return out
end


"""
    apply_parallel!(out, opr, state)

Perform `out += opr * state`. Apply the operator representation `opr` to the
column vector `state` and *add* it to the column vector `out`.
Multi-threaded version.
"""
function apply_parallel!(
    out::AbstractVector,
    opr::AbstractOperatorRepresentation{S},
    state::AbstractVector
) where {S}
    # w_r += sum_r  A_rc v_c
    nrows, ncols = size(opr)
    if length(out) != nrows
        throw(DimensionMismatch("out has length $(length(out)) != dimension $(nrows)"))
    elseif length(state) != ncols
        throw(DimensionMismatch("state has length $(length(state)) != dimension $(ncols)"))
    end
    Threads.@threads for irow in 1:nrows
        for (icol::Int, amplitude::S) in get_row_iterator(opr, irow)
            if 1 <= icol <= ncols
                @inbounds out[irow] += amplitude * state[icol]
            end
        end
    end
    return out
end


# 2/4. M = O * M

"""
    apply_serial!(out, opr, state)

Perform `out += opr * state`. Apply the operator representation `opr` to 
the matrix `state`, whose columns are vectors, and *add* it to the columns
of the matrix `out`.
Single-threaded version.
"""
function apply_serial!(
    out::AbstractMatrix,
    opr::AbstractOperatorRepresentation{S},
    state::AbstractMatrix
) where {S}
    # w_r += sum_r  A_rc v_c
    nrows, ncols = size(opr)
    if size(out, 1) != nrows
        throw(DimensionMismatch("out has $(size(out, 1)) rows != dimension $(nrows)"))
    elseif size(state, 1) != ncols
        throw(DimensionMismatch("state has $(size(state, 1)) rows != dimension $(ncols)"))
    elseif size(state, 2) != size(out, 2)
        throw(DimensionMismatch("state has $(size(state, 2)) columns != out has $(size(out, 2)) columns"))
    end
    mcol = size(state, 2)
    for irow in 1:nrows
        for (icol::Int, amplitude::S) in get_row_iterator(opr, irow)
            if 1 <= icol <= ncols
                @simd for j in 1:mcol
                    @inbounds out[irow, j] += amplitude * state[icol, j]
                end
            end
        end
    end
    return out
end


"""
    apply_parallel!(out, opr, state)

Perform `out += opr * state`. Apply the operator representation `opr` to 
the matrix `state`, whose columns are vectors, and *add* it to the columns
of the matrix `out`.
Multi-threaded version.
"""
function apply_parallel!(
    out::AbstractMatrix,
    opr::AbstractOperatorRepresentation{S},
    state::AbstractMatrix
) where {S}
    # w_r += sum_r  A_rc v_c
    nrows, ncols = size(opr)
    if size(out, 1) != nrows
        throw(DimensionMismatch("out has size $(size(out)). First dimension does not match the row dimension of the operator $(nrows)"))
    elseif size(state, 1) != ncols
        throw(DimensionMismatch("state has size $(size(state)). First dimension does not match the row dimension of the operator $(ncols)"))
    elseif size(state, 2) != size(out, 2)
        throw(DimensionMismatch("state has $(size(state, 2)) columns != out has $(size(out, 2)) columns"))
    end
    mcol = size(state, 2)
    Threads.@threads for irow in 1:nrows
        for (icol::Int, amplitude::S) in get_row_iterator(opr, irow)
            if 1 <= icol <= ncols
                @simd for j in 1:mcol
                    @inbounds out[irow, j] += amplitude * state[icol, j]
                end
            end
        end
    end
    return out
end


# 3/4. V = V * O

"""
    apply_serial!(out, state, opr)

Perform `out += state * opr`. Apply the operator representation `opr` to the
row vector `state` and *add* it to the row vector `out`.
Return `out`.
Single-threaded version.
"""
function apply_serial!(
    out::AbstractVector,
    state::AbstractVector,
    opr::AbstractOperatorRepresentation{S}
) where {S}
    # w_c += sum_r v_r A_rc
    nrows, ncols = size(opr)
    if length(out) != ncols
        throw(DimensionMismatch("out has length $(length(out)) != dimension $(ncols)"))
    elseif length(state) != nrows
        throw(DimensionMismatch("state has length $(length(state)) != dimension $(nrows)"))
    end
    for icol in 1:ncols
        for (irow::Int, amplitude::S) in get_column_iterator(opr, icol)
            if 1 <= irow <= nrows
                @inbounds out[icol] += state[irow] * amplitude
            end
        end
    end
    return out
end


"""
    apply_parallel!(out, state, opr)

Perform `out += state * opr`. Apply the operator representation `opr` to the
row vector `state` and *add* it to the row vector `out`.
Return `out`.
Multi-threaded version.
"""
function apply_parallel!(
    out::AbstractVector,
    state::AbstractVector,
    opr::AbstractOperatorRepresentation{S}
) where {S}
    # w(c) += sum_(r) v(r) A(r,c)
    nrows, ncols = size(opr)
    if length(out) != ncols
        throw(DimensionMismatch("out has length $(length(out)) != dimension $(ncols)"))
    elseif length(state) != nrows
        throw(DimensionMismatch("state has length $(length(state)) != dimension $(nrows)"))
    end
    Threads.@threads for icol in 1:ncols
        for (irow::Int, amplitude::S) in get_column_iterator(opr, icol)
            if 1 <= irow <= nrows
                @inbounds out[icol] += state[irow] * amplitude
            end
        end
    end
    return out
end


# 4/4. M = M * O

"""
    apply_serial!(out, state, opr)

Perform `out += state * opr`. Apply the operator representation `opr` to
the matrix `state`, whose rows are vectors, and *add* it to the rows
of the matrix `out`.
Single-threaded version.
"""
function apply_serial!(
    out::AbstractMatrix,
    state::AbstractMatrix,
    opr::AbstractOperatorRepresentation{S}
) where {S}
    # w_c += sum_r v_r A_rc
    nrows, ncols = size(opr)
    @boundscheck if size(out, 2) != ncols
        throw(DimensionMismatch("out has length $(size(out, 2)) != dimension $(ncols)"))
    elseif size(state, 2) != nrows
        throw(DimensionMismatch("state has length $(size(state, 2)) != dimension $(nrows)"))
    elseif size(state, 1) != size(out, 1)
        throw(DimensionMismatch("state has $(size(state, 1)) rows != out has $(size(out, 1)) rows"))
    end
    mrows = size(state, 1)
    for icol in 1:ncols
        for (irow::Int, amplitude::S) in get_column_iterator(opr, icol)
            if 1 <= irow <= nrows
                @simd for j in 1:mrows
                    @inbounds out[j, icol] += state[j, irow] * amplitude
                end
            end
        end
    end
    return out
end


"""
    apply_parallel!(out, state, opr)

Perform `out += state * opr`. Apply the operator representation `opr` to
the matrix `state`, whose rows are vectors, and *add* it to the rows
of the matrix `out`.
Multi-threaded version.
"""
function apply_parallel!(
    out::AbstractMatrix,
    state::AbstractMatrix,
    opr::AbstractOperatorRepresentation{S}
) where {S}
    # w(c) += sum_(r) v(r) A(r,c)
    nrows, ncols = size(opr)
    if size(out, 2) != ncols
        throw(DimensionMismatch("out has length $(length(out)) != dimension $(ncols)"))
    elseif size(state, 2) != nrows
        throw(DimensionMismatch("state has length $(length(state)) != dimension $(nrows)"))
    elseif size(state, 1) != size(out, 1)
        throw(DimensionMismatch("state has $(size(state, 1)) rows != out has $(size(out, 1)) rows"))
    end
    mrows = size(state, 1)
    Threads.@threads for icol in 1:ncols
        for (irow::Int, amplitude::S) in get_column_iterator(opr, icol)
            if 1 <= irow <= nrows
                @simd for j in 1:mrows
                    @inbounds out[j, icol] += state[j, irow] * amplitude
                end
            end
        end
    end    
    return out
end

