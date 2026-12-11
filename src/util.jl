export IntegerModulo

export make_bitmask
export bitsplit, bitjoin
export choptol!
export merge_vec

"""
    IntegerModulo{N}

Implement Zₙ.
"""
struct IntegerModulo{N}
    value::Int
    IntegerModulo{N}(value::Integer) where N = new{N}(mod(value, N))
end


Base.:(+)(lhs::IntegerModulo{N}) where N = lhs
Base.:(-)(lhs::IntegerModulo{N}) where N = IntegerModulo{N}(-lhs.value)

Base.:(+)(lhs::IntegerModulo{N}, rhs::IntegerModulo{N}) where N = IntegerModulo{N}(lhs.value + rhs.value)
Base.:(+)(lhs::IntegerModulo{N}, rhs::Integer) where N = IntegerModulo{N}(lhs.value + rhs)
Base.:(+)(lhs::Integer, rhs::IntegerModulo{N}) where N = IntegerModulo{N}(lhs + rhs.value)

Base.:(-)(lhs::IntegerModulo{N}, rhs::IntegerModulo{N}) where N = IntegerModulo{N}(lhs.value - rhs.value)
Base.:(-)(lhs::IntegerModulo{N}, rhs::Integer) where N = IntegerModulo{N}(lhs.value - rhs)
Base.:(-)(lhs::Integer, rhs::IntegerModulo{N}) where N = IntegerModulo{N}(lhs - rhs.value)

Base.:(*)(lhs::IntegerModulo{N}, rhs::IntegerModulo{N}) where N = IntegerModulo{N}(lhs.value * rhs.value)
Base.:(*)(lhs::IntegerModulo{N}, rhs::Integer) where N = IntegerModulo{N}(lhs.value * rhs)
Base.:(*)(lhs::Integer, rhs::IntegerModulo{N}) where N = IntegerModulo{N}(lhs * rhs.value)

Base.:(==)(lhs::IntegerModulo{N}, rhs::IntegerModulo{N}) where N = lhs.value == rhs.value
Base.:(==)(lhs::IntegerModulo{N}, rhs::Integer) where N = lhs.value == rhs
Base.:(==)(lhs::Integer, rhs::IntegerModulo{N}) where N = lhs == rhs.value

tuplelength(::Type{<:NTuple{N, Any}}) where N = N
tuplelength(::NTuple{N, Any}) where N = N

tupleadd(l::T, r::T) where {T<:Tuple} = l .+ r
tuplesubtract(l::T, r::T) where {T<:Tuple} = l .- r

tuplezero(::Type{T}) where {T<:Tuple} = ((zero(S) for S in T.parameters)...,)
tupleone(::Type{T}) where {T<:Tuple} = ((one(S) for S in T.parameters)...,)

tuplezero(::T) where {T<:Tuple} = ((zero(S) for S in T.parameters)...,)
tupleone(::T) where {T<:Tuple} = ((one(S) for S in T.parameters)...,)

"""
    make_bitmask(msb, [BR=UInt])
    make_bitmask(msb, lsb, [BR=UInt])

Return a bit mask of type `BR` whose bits `lsb, lsb+1, …, msb-1` are set (counting from
zero at the least significant bit), and the others unset. `lsb` defaults to 0,
in which case the lowest `msb` bits are set.

# Examples
```jldoctest
julia> using QuantumHamiltonian

julia> make_bitmask(3, UInt8)
0x07

julia> make_bitmask(5, 2, UInt8)
0x1c
```
"""
function make_bitmask(msb::Integer, ::Type{BR}=UInt) where {BR<:Unsigned}
    return one(BR) << msb - one(BR)
end

function make_bitmask(msb::Integer, lsb::Integer, ::Type{BR}=UInt) where {BR<:Unsigned}
    mask = one(BR) << msb - one(BR)
    submask = one(BR) << lsb - one(BR)
    return mask ⊻ submask
end

"""
    bitsplit(bitwidths, bvec)

Split the binary number `bvec` into a tuple of binary numbers, the `i`th of which has
`bitwidths[i]` bits. The first element takes the least significant bits.
It is the inverse of [`bitjoin`](@ref).

# Examples
```jldoctest
julia> using QuantumHamiltonian

julia> bitsplit((2, 3), 0b10111)
(0x03, 0x05)
```
"""
function bitsplit(bitwidths::NTuple{N, Integer}, bvec::BR) where {N, BR<:Unsigned}
    out = BR[]
    for wi in bitwidths
        @boundscheck wi >= 0 || throw(ArgumentError("bitwidths should be nonnegative"))
        mi = make_bitmask(wi, BR)
        push!(out, mi & bvec)
        bvec >>= wi
    end
    return tuple(out...)
end

"""
    bitjoin(bitwidths, bvecs, [BR])

Join the binary numbers `bvecs` into a single binary number of type `BR` (the type of the
elements of `bvecs`, by default), using the lowest `bitwidths[i]` bits of `bvecs[i]`.
The first element is put at the least significant bits.
It is the inverse of [`bitsplit`](@ref).

# Examples
```jldoctest
julia> using QuantumHamiltonian

julia> bitjoin((2, 3), (0x03, 0x05))
0x17
```
"""
function bitjoin(
    bitwidths::Tuple{Integer, Vararg{Integer, N}},
    bvecs::Tuple{BRi, Vararg{BRi, N}},
    ::Type{BR}=BRi,
) where {N, BRi<:Unsigned, BR<:Unsigned}
    bvec = zero(BR)
    for i in (N+1):-1:1
        wi = bitwidths[i]
        @boundscheck wi >= 0 || throw(ArgumentError("bitwidths should be nonnegative"))
        bi = bvecs[i]
        mi = make_bitmask(wi, BRi)
        bvec <<= wi
        bvec |= bi & mi
    end
    return bvec
end

bitjoin(::Tuple{}, ::Tuple{}, ::Type{BR}) where {BR<:Unsigned} = zero(BR)

"""
    merge_vec(x, y)

Merge two sorted vectors `x` and `y` into a single sorted vector.
Elements appearing in both are all kept, so the length of the result is the sum of the
lengths of the two.
"""
function merge_vec(x::AbstractVector{T}, y::AbstractVector{T})::Vector{T} where {T}
    (nx, ny) = (1, 1)
    z = T[]
    sizehint!(z, length(x) + length(y))
    while nx <= length(x) && ny <= length(y)
        if x[nx] < y[ny]
            push!(z, x[nx])
            nx += 1
        elseif y[ny] < x[nx]
            push!(z, y[ny])
            ny += 1
        else
            push!(z, x[nx])
            push!(z, y[ny])
            nx += 1
            ny += 1
        end
    end
    if nx <= length(x)
        append!(z, x[n] for n in nx:length(x))
    elseif ny <= length(y)
        append!(z, y[n] for n in ny:length(y))
    end
    return z
end

"""
    choptol!(d::Dict, tol)

Delete, in place, the entries of the dictionary `d` whose values have absolute value
smaller than `tol`, and return `d`.
"""
function choptol!(d::Dict{K, V}, tol::Real) where {K, V<:Number}
    to_delete = K[k for (k, v) in d if abs(v) < tol]
    for k in to_delete
        delete!(d, k)
    end
    return d
end


"""
    splitblock

Split n into b blocks.
"""
function splitblock(n::Integer, b::Integer)::Vector{Int}
    (n < 0) && throw(ArgumentError("n cannot be negative"))
    (b <= 0) && throw(ArgumentError("b must be positive"))
    blocksize = n ÷ b
    blocks = blocksize * ones(Int, b)
    r = n - (blocksize * b)
    blocks[1:r] .+= 1
    return blocks
end


"""
    splitrange
"""
function splitrange(range::AbstractVector{<:Integer}, b::Integer)
    nblocks = b
    block_sizes = splitblock(length(range), nblocks)
    block_offsets = cumsum([1, block_sizes...])
    return [range[block_offsets[iblock]:block_offsets[iblock+1]-1] for iblock in 1:nblocks]
end


"""
    compress(bitwidths, data, BR)

Compress data array into a binary integer of type BR.
"""
function compress(bitwidths::AbstractVector{<:Integer}, data::AbstractVector{<:Integer}, ::Type{BR}) where {BR<:Unsigned}
    n = length(bitwidths)
    @boundscheck if length(data) != n
        throw(ArgumentError("lengths of bitwidths and data have to match ($(length(bitwidths)) != $(length(data)))"))
    end
    bitoffsets = [0, cumsum(bitwidths)...]
    @boundscheck if bitoffsets[end] > sizeof(BR) * 8
        throw(ArgumentError("type $BR too small to represent data. Need $(bitoffsets[end]) bits."))
    end

    out = zero(BR)
    for i in 1:n
        @boundscheck if data[i] < 0 || data[i] >= (1<<bitwidths[i])
            throw(ArgumentError("value $(data[i]) too large to be represented with $(bitwidths[i]) bits."))
        end
        out |= BR(data[i]) << bitoffsets[i]
    end
    return out
end

