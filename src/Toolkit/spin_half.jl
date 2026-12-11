"""
    spin_half_system(n_sites, [BR=UInt])

Create a Hilbert space of a spin-1/2 system of `n_sites` sites, with binary type `BR` for the
operators. Each site has two states, `"Up"` (state 1, quantum number `1`) and `"Dn"`
(state 2, quantum number `-1`); the quantum number is `2Sz`.

# Returns
- `(hilbert_space, pauli)`: `pauli(isite, j)` is the **Pauli** operator at site `isite`,
  see [`pauli_matrix`](@ref). `j` is one of `:x`, `:y`, `:z`, `:+`, `:-`; any other symbol
  throws an `ArgumentError`.

The operators are Pauli matrices `σ`, not spin operators `S = σ/2`: `σx`, `σy`, and `σz`
have eigenvalues `±1`, and `pauli(i, :+)` is `|Up⟩⟨Dn|` with amplitude 1, so that
`σx = σ⁺ + σ⁻` and `σy = -i(σ⁺ - σ⁻)` (note that this `σ⁺` is `(σx + iσy)/2`, equal to `S⁺`).
The amplitudes are integers (complex integers for `:y`).

This differs from [`spin_system`](@ref)`(n_sites, 1//2)`, whose returned function gives the
spin operators `Sx = σx/2`, `Sy = σy/2`, `Sz = σz/2` with floating-point amplitudes and whose
states are named `"Sz=1//2"` and `"Sz=-1//2"`. A Heisenberg exchange written with the
Pauli operators is four times that written with the spin operators.
"""
function spin_half_system(n_sites::Integer, ::Type{BR}=UInt) where {BR<:Unsigned}
    if n_sites > sizeof(BR) * 8
        throw(ArgumentError("spin half system of $n_sites sites cannot be expressed using $BR"))
    end
    up = State("Up", 1)
    dn = State("Dn", -1)
    spin_site = Site([up, dn])
    hilbert_space = HilbertSpace([spin_site for i in 1:n_sites])
    pauli(isite::Integer, j::Symbol) = pauli_matrix(hilbert_space, isite, j, BR)
    return (hilbert_space, pauli)
end


"""
    pauli_matrix(hs, isite, j)

Return an Operator for Pauli Matrix at site `isite`.
`j` is one of `:x`, `:y`, `:z`, `:+`, `:-`.
The site must have two states; state 1 is taken as up and state 2 as down.
`:x`, `:y`, `:z` have eigenvalues `±1`, and `:+` (`:-`) is the raising (lowering) operator
with matrix element 1, i.e. `(σx ± iσy)/2`.
"""
function pauli_matrix(hs::HilbertSpace, isite::Integer, j::Symbol, ::Type{BR}=UInt) where {BR<:Unsigned}
    if j == :x
        return pure_operator(hs, isite, 1, 2, 1, BR) + pure_operator(hs, isite, 2, 1, 1, BR)
    elseif j == :y
        return pure_operator(hs, isite, 1, 2, -im, BR) + pure_operator(hs, isite, 2, 1, im, BR)
    elseif j == :z
        return pure_operator(hs, isite, 1, 1, 1, BR) + pure_operator(hs, isite, 2, 2, -1, BR)
    elseif j == :+
        return pure_operator(hs, isite, 1, 2, 1, BR)
    elseif j == :-
        return pure_operator(hs, isite, 2, 1, 1, BR)
    else
        throw(ArgumentError("pauli matrix of type $(j) not supported"))
    end
end
