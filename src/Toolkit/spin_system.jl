function spin_system(n_sites::Integer, S::Integer, ::Type{BR}=UInt) where {BR<:Unsigned}
    return spin_system(n_sites, S//1, BR)
end

"""
    spin_system(n_sites, S=1//2, [BR=UInt])

Create a Hilbert space of a spin-`S` system of `n_sites` sites, with binary type `BR` for the
operators. `S` is a positive integer or half-integer (`Integer` or `Rational`).
The local states are ordered from `Sz = +S` (state 1) down to `Sz = -S`, are named
`"Sz=\$Sz"` (e.g. `"Sz=1//2"`), and each carries the quantum number `2Sz`.

# Returns
- `(hilbert_space, spin)`: `spin(isite, j)` is the **spin** operator at site `isite`.
  `j` is one of `:x`, `:y`, `:z`, `:+`, `:-`; any other symbol throws an `ArgumentError`.

The operators are the spin operators with `ħ = 1`: `spin(i, :z)` has eigenvalues
`S, S-1, …, -S`, `spin(i, :+)` and `spin(i, :-)` are the ladder operators with
`⟨m±1|S±|m⟩ = √(S(S+1) - m(m±1))`, `Sx = (S⁺ + S⁻)/2`, and `Sy = -i(S⁺ - S⁻)/2`, so that
`Sx² + Sy² + Sz² = S(S+1)`. The amplitudes are `Float64` (`ComplexF64` for `:y`).

For `S = 1//2` these are half the Pauli matrices: `spin(i, :x)`, `spin(i, :y)`, `spin(i, :z)`
are `σx/2`, `σy/2`, `σz/2`, whereas the function returned by [`spin_half_system`](@ref)
gives the Pauli matrices `σx`, `σy`, `σz` themselves. The `:+` and `:-` operators of the two
are the same.
"""
function spin_system(n_sites::Integer, S::Rational=1//2, ::Type{BR}=UInt) where {BR<:Unsigned}
    if (S <= 0)
        throw(ArgumentError("S needs to positive"))
    elseif !(denominator(S) == 1 || denominator(S) == 2)
        throw(ArgumentError("S needs to be either integer or half-integer"))
    end
    site = Site([State("Sz=$Sz", Int(2*Sz)) for Sz in S:-1:-S])
    hilbert_space = HilbertSpace([site for i in 1:n_sites])
    twoS = Int(S*2)

    if ceil(Int, log2(twoS + 1 - eps(Float64)))*n_sites > sizeof(BR) * 8
        throw(ArgumentError("spin $S system of $n_sites sites cannot be expressed using $BR"))
    end

    Ssq = 0.25 * twoS * (twoS+2)
    Sr = float(S)
    function spin(isite::Integer, j::Symbol)
        A(k::Integer) = sqrt(Ssq - (Sr-k)*(Sr-k+1)) # offdiagonal amplitude
        # m = S - k
        if j == :+
            return sum(pure_operator(hilbert_space, isite, k, k+1, A(k), BR) for k in 1:twoS)
        elseif j == :-
            return sum(pure_operator(hilbert_space, isite, k+1, k, A(k), BR) for k in 1:twoS)
        elseif j == :x
            Sp = sum(pure_operator(hilbert_space, isite, k, k+1, A(k), BR) for k in 1:twoS)
            Sm = sum(pure_operator(hilbert_space, isite, k+1, k, A(k), BR) for k in 1:twoS)
            return (Sp + Sm) * 0.5
        elseif j == :y
            Sp = sum(pure_operator(hilbert_space, isite, k, k+1, A(k), BR) for k in 1:twoS)
            Sm = sum(pure_operator(hilbert_space, isite, k+1, k, A(k), BR) for k in 1:twoS)
            return (Sp - Sm) * (-0.5im)
        elseif j == :z
            return sum(pure_operator(hilbert_space, isite, k+1, k+1, Sr - k, BR) for k in 0:twoS)
        else
            throw(ArgumentError("spin component of type $(j) not supported"))
        end
    end
    return (hilbert_space, spin)
end
