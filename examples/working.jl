# Operators acting on sparse states, without building a matrix representation.

using QuantumHamiltonian

up = State("Up", 1)
dn = State("Dn", -1)
spin_site = Site([up, dn])

n1 = 4
n2 = 4
n_sites = n1 * n2
hs = HilbertSpace([spin_site for i in 1:n_sites])

# Pauli operators: sigma(i, :x), sigma(i, :y), sigma(i, :z), sigma(i, :+), sigma(i, :-)
sigma(i::Integer, j::Symbol) = QuantumHamiltonian.Toolkit.pauli_matrix(hs, i, j)

# Operators multiply and add; the result is a SumOperator of PureOperators,
# each of which maps a basis state to a basis state times an amplitude.
kpo = simplify(sigma(3, :x) * sigma(1, :z))
@show kpo

# Basis states, labeled by their binary representation: all up, and site 1 down.
ψ1 = SparseState{ComplexF64, UInt}(UInt(0x0))
ψ2 = SparseState{ComplexF64, UInt}(UInt(0x1))

@show ψ1
@show ψ2
@show sigma(1, :x)
@show apply(sigma(1, :x), ψ1)   # flips site 1: equal to ψ2
@show apply(ψ1, sigma(1, :x))   # the operator acting to the left
@show apply(kpo, ψ1)

# Operators add; simplify merges equal terms.
H = sigma(2, :x)
H2 = simplify(H + H)
@show H2
@show apply(H2, ψ1)
