"""
    QuantumHamiltonian

Construction of quantum many-body Hamiltonians: Hilbert spaces built from sites with
local states and Abelian quantum numbers, operators on them, their (matrix-free) matrix
representations in quantum number sectors, and the reduction of the representations with
lattice symmetries.
"""
module QuantumHamiltonian

using StaticArrays
using SparseArrays

# workaround?
import LatticeTools.dimension

include("util.jl")
include("indexedvector.jl")

include("HilbertSpace.jl")
include("Operator.jl")
include("Representation.jl")
include("Symmetry.jl")
include("Toolkit.jl")

include("prettyprintln.jl")
include("deprecated.jl")

end
