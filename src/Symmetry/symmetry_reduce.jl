export symmetry_reduce, symmetry_reduce_serial, symmetry_reduce_parallel
export symmetry_reduce!, symmetry_reduce_serial!, symmetry_reduce_parallel!
export symmetry_unreduce


"""
    symmetry_reduce(rhsr, large_vector)
    symmetry_reduce_serial(rhsr, large_vector)
    symmetry_reduce_parallel(rhsr, large_vector)

Reduce a large vector into the reduced hilbert space representation.
Simply throw away components that don't fit.
`symmetry_reduce` calls the serial version when Julia runs with one thread,
and the parallel version otherwise.
"""
function symmetry_reduce(
    rhsr::ReducedHilbertSpaceRepresentation{HSR, BR, C},
    large_vector::AbstractVector{Si}
) where {HSR, BR, C, Si<:Number}
    symred = Threads.nthreads() == 1 ? symmetry_reduce_serial : symmetry_reduce_parallel
    return symred(rhsr, large_vector)
end


function symmetry_reduce_serial(
    rhsr::ReducedHilbertSpaceRepresentation{HSR, BR, C},
    large_vector::AbstractVector{Si}
) where {HSR, BR, C, Si<:Number}
    if length(large_vector) != dimension(rhsr.parent)
        throw(DimensionMismatch("Dimension of the input vector should match the larger representation"))
    end
    So = promote_type(C, Si)
    small_vector = zeros(So, dimension(rhsr))
    # (i_p | i_r | ampl) indicates : U_(p, r) = ampl
    for (i_p, i_r) in enumerate(rhsr.basis_mapping_index)
        if i_r > 0
            @inbounds ampl = rhsr.basis_mapping_amplitude[i_p]
            # H_r = U† H U
            @inbounds small_vector[i_r] += conj(ampl) * large_vector[i_p]
        end
    end
    return small_vector
end


function symmetry_reduce_parallel(
    rhsr::ReducedHilbertSpaceRepresentation{HSR, BR, C},
    large_vector::AbstractVector{Si}
) where {HSR, BR, C, Si<:Number}
    if length(large_vector) != dimension(rhsr.parent)
        throw(DimensionMismatch("Dimension of the input vector should match the larger representation"))
    end
    So = promote_type(C, Si)
    # (i_p | i_r | ampl) indicates : U_(p, r) = ampl
    n_p = length(rhsr.basis_mapping_index)
    n_r = dimension(rhsr)
    # One task and one buffer per chunk (not per threadid(), which is unsafe).
    nchunks = max(1, min(Threads.nthreads(), n_p))
    tasks = map(Iterators.partition(1:n_p, cld(max(n_p, 1), nchunks))) do chunk
        Threads.@spawn begin
            local local_small_vector = zeros(So, n_r)
            for i_p in chunk
                @inbounds i_r = rhsr.basis_mapping_index[i_p]
                if i_r > 0
                    @inbounds ampl = rhsr.basis_mapping_amplitude[i_p]
                    # H_r = U† H U
                    @inbounds local_small_vector[i_r] += conj(ampl) * large_vector[i_p]
                end
            end
            local_small_vector
        end
    end
    small_vector = zeros(So, n_r)
    for t in tasks
        small_vector .+= fetch(t)
    end
    return small_vector
end

"""
    symmetry_reduce!(out, rhsr, large_vector)

Reduce `large_vector`, a vector in the parent representation of `rhsr`, into the reduced
Hilbert space representation `rhsr`, add the result to `out`, and return `out`.
`out` is not overwritten: fill it with zeros first to get the reduced vector alone.
`symmetry_reduce!` calls [`symmetry_reduce_serial!`](@ref) when Julia runs with one thread,
and [`symmetry_reduce_parallel!`](@ref) otherwise.
Throw a `DimensionMismatch` if the lengths of `out` and `large_vector` are not the
dimensions of `rhsr` and its parent.
"""
function symmetry_reduce!(
    out::AbstractVector{So},
    rhsr::ReducedHilbertSpaceRepresentation{HSR, BR, C},
    large_vector::AbstractVector{Si}
) where {HSR, BR, C, Si<:Number, So<:Number}
    symred = Threads.nthreads() == 1 ? symmetry_reduce_serial! : symmetry_reduce_parallel!
    return symred(out, rhsr, large_vector)
end


"""
    symmetry_reduce_serial!(out, rhsr, large_vector)

Single-threaded version of [`symmetry_reduce!`](@ref).
"""
function symmetry_reduce_serial!(
    out::AbstractVector{So},
    rhsr::ReducedHilbertSpaceRepresentation{HSR, BR, C},
    large_vector::AbstractVector{Si}
) where {HSR, BR, C, Si<:Number, So<:Number}
    if length(large_vector) != dimension(rhsr.parent)
        throw(DimensionMismatch("Dimension of the input vector should match the larger representation"))
    end
    if length(out) != dimension(rhsr)
        throw(DimensionMismatch("Dimension of the output vector should match the smaller representation"))
    end
    # (i_p | i_r | ampl) indicates : U_(p, r) = ampl
    for (i_p, i_r) in enumerate(rhsr.basis_mapping_index)
        if i_r > 0
            @inbounds ampl = rhsr.basis_mapping_amplitude[i_p]
            # H_r = U† H U
            @inbounds val = conj(ampl) * large_vector[i_p]
            @inbounds out[i_r] += val
        end
    end
    return out
end


"""
    symmetry_reduce_parallel!(out, rhsr, large_vector)

Multi-threaded version of [`symmetry_reduce!`](@ref).
"""
function symmetry_reduce_parallel!(
    out::AbstractVector{So},
    rhsr::ReducedHilbertSpaceRepresentation{HSR, BR, C},
    large_vector::AbstractVector{Si},
) where {HSR, BR, C, Si<:Number, So<:Number}
    if length(large_vector) != dimension(rhsr.parent)
        throw(DimensionMismatch("Dimension of the input vector should match the larger representation"))
    end
    if length(out) != dimension(rhsr)
        throw(DimensionMismatch("Dimension of the output vector should match the smaller representation"))
    end
    # (i_p | i_r | ampl) indicates : U_(p, r) = ampl
    n_p = length(rhsr.basis_mapping_index)
    n_r = dimension(rhsr)
    # One task and one buffer per chunk (not per threadid(), which is unsafe).
    nchunks = max(1, min(Threads.nthreads(), n_p))
    tasks = map(Iterators.partition(1:n_p, cld(max(n_p, 1), nchunks))) do chunk
        Threads.@spawn begin
            local local_small_vector = zeros(So, n_r)
            for i_p in chunk
                @inbounds i_r = rhsr.basis_mapping_index[i_p]
                if i_r > 0
                    @inbounds ampl = rhsr.basis_mapping_amplitude[i_p]
                    # H_r = U† H U
                    @inbounds local_small_vector[i_r] += conj(ampl) * large_vector[i_p]
                end
            end
            local_small_vector
        end
    end
    for t in tasks
        out .+= fetch(t)
    end
    return out
end


@doc raw"""
    symmetry_unreduce(rhsr, small_vector)

Expand `small_vector`, a vector in the reduced Hilbert space representation `rhsr`,
to a vector in the parent representation of `rhsr`:

```math
\begin{pmatrix} l_1 \\ \vdots \\ l_n \end{pmatrix}
=
U
\begin{pmatrix} s_1 \\ \vdots \\ s_m \end{pmatrix}
```

where ``n`` and ``m`` are the dimensions of the parent and the reduced representations,
and the columns of the ``n \times m`` isometry ``U`` are the symmetry-adapted basis states.
[`symmetry_reduce`](@ref) applies ``U^{\dagger}``.
Throw a `DimensionMismatch` if the length of `small_vector` is not the dimension of `rhsr`.
"""
function symmetry_unreduce(
    rhsr::ReducedHilbertSpaceRepresentation{HSR, BR, C},
    small_vector::AbstractVector{Si}
) where {HSR, BR, C, Si<:Number}
    if length(small_vector) != dimension(rhsr)
        throw(DimensionMismatch("Dimension of the input vector should match the reduced representation"))
    end
    So = promote_type(C, Si)
    large_vector = zeros(So, dimension(rhsr.parent))
    for (i_p, i_r) in enumerate(rhsr.basis_mapping_index)
        if i_r > 0
            ampl = rhsr.basis_mapping_amplitude[i_p]
            # H_r = U† H U
            large_vector[i_p] += ampl * small_vector[i_r]
        end
    end
    return large_vector
end
