"""
    QuantumHamiltonian.Toolkit

Convenience functions for commonly used systems and quantities: spin systems
(`spin_half_system`, `spin_system`, `pauli_matrix`), product states (`product_state`),
and statistics of operator representations (`estimate_density`).
None of its names are exported from `QuantumHamiltonian`.
"""
module Toolkit

using ..QuantumHamiltonian

include("Toolkit/spin_half.jl")
include("Toolkit/spin_system.jl")
include("Toolkit/product_state.jl")
include("Toolkit/statistics.jl")

end
