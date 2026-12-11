export LocalGeneralizedPermutation

using GroupTools

"""
    LocalGeneralizedPermutation{A} <: GroupTools.AbstractSymmetryOperation
    LocalGeneralizedPermutation(operations::AbstractVector{GeneralizedPermutation{A}})

Symmetry operation which acts on every site separately: the local states of site `i` are
permuted and multiplied by phases according to the generalized permutation `operations[i]`.
The number of operations must be the number of sites, and the size of each generalized
permutation must be the dimension of its site.
Two such operations are multiplied site by site.

# Fields
- `operations::Vector{GeneralizedPermutation{A}}`
"""
struct LocalGeneralizedPermutation{A} <: GroupTools.AbstractSymmetryOperation
    operations::Vector{GeneralizedPermutation{A}}
    LocalGeneralizedPermutation(operations::AbstractVector{GeneralizedPermutation{A}}) where {A} = new{A}(operations)
end

function Base.:(*)(lhs::LocalGeneralizedPermutation, rhs::LocalGeneralizedPermutation)
    return LocalGeneralizedPermutation(lhs.operations .* rhs.operations)
end

function LatticeTools.isidentity(arg::LocalGeneralizedPermutation)
    return all(LatticeTools.isidentity, arg.operations)
end

Base.inv(arg::LocalGeneralizedPermutation) = LocalGeneralizedPermutation(inv.(arg.operations))

Base.hash(arg::L, h::UInt) where {L<:LocalGeneralizedPermutation} = hash(L, hash(arg.operations, h))


#     return DirectProductOperation(lhs, rhs)
# end


function Base.:(==)(lhs::LocalGeneralizedPermutation, rhs::LocalGeneralizedPermutation)
    return all(lhs.operations .== rhs.operations)
end


function (permutation::SitePermutation)(op::LocalGeneralizedPermutation)
    out = similar(op.operations)
    for (i, x) in enumerate(op.operations)
        out[permutation(i)] = x
    end
    return LocalGeneralizedPermutation(out)
end

