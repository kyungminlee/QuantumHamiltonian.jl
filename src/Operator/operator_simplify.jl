export simplify
export canonicalize


"""
    simplify

Simplify the given operator.
"""
simplify(op::NullOperator; tol::Real=0) = op


function simplify(op::PureOperator{S, BR}; tol::Real=Base.rtoldefault(S)) where {S<:Real, BR}
    if isapprox(op.amplitude, zero(S); atol=tol)
        return NullOperator()
    else
        return op
    end
end


function simplify(op::PureOperator{Complex{S}, BR}; tol::Real=Base.rtoldefault(S)) where {S<:Real, BR}
    if isapprox(abs(op.amplitude), zero(S); atol=tol)
        return NullOperator()
    elseif isapprox(imag(op.amplitude), zero(S); atol=tol)
        return real(op)
    else
        return op
    end
end


function simplify(so::SumOperator{S, BR}; tol::Real=Base.rtoldefault(real(S))) where {S, BR}
    terms::Vector{PureOperator{S, BR}} = filter((x) -> !isa(x, NullOperator), [simplify(t; tol=tol) for t in so.terms])

    isempty(terms) && return NullOperator()

    sort!(terms; lt=isless)
    new_terms = PureOperator{S, BR}[]

    bm::BR = terms[1].bitmask
    br::BR = terms[1].bitrow
    bc::BR = terms[1].bitcol
    am::S  = terms[1].amplitude

    for term in terms[2:end]
        if (bm == term.bitmask) && (br == term.bitrow) && (bc == term.bitcol)
            am += term.amplitude
        else
            if !isapprox(am, zero(S); atol=tol)
                push!(new_terms, PureOperator{S, BR}(bm, br, bc, am))
            end
            bm = term.bitmask
            br = term.bitrow
            bc = term.bitcol
            am = term.amplitude
        end
    end

    if !isapprox(am, zero(S); atol=tol)
        push!(new_terms, PureOperator{S, BR}(bm, br, bc, am))
    end

    if isempty(new_terms)
        return NullOperator()
    end

    R = real(S)
    if S <: Complex && isapprox(maximum(abs(imag(t.amplitude)) for t in new_terms), zero(R); atol=tol)
        if length(new_terms) == 1
            return real(new_terms[1])
        else
            return SumOperator{R, BR}(real.(new_terms))
        end
    else
        if length(new_terms) == 1
            return new_terms[1]
        else
            return SumOperator{S, BR}(new_terms)
        end
    end
end



"""
    canonicalize(op; tol=Base.rtoldefault(real(scalartype(op))))

Return the standard form of the operator `op`: every factor `|0⟩⟨0|` of a bit is rewritten
as `I - |1⟩⟨1|`, and the result is [`simplify`](@ref)'d with the tolerance `tol`.

On each bit, the identity, `|1⟩⟨1|`, `|0⟩⟨1|` and `|1⟩⟨0|` are linearly independent, so the
terms of the standard form are linearly independent: two operators are equal if and only if
their standard forms are, and an operator is zero if and only if its standard form is
`NullOperator()` (with `tol=0`, exactly). `simplify` alone does not detect, for example, that
`σˣσˣ - 1` or `σ⁺σ⁻ + σ⁻σ⁺ - 1` is zero.

A term with `k` factors `|0⟩⟨0|` expands to `2^k` terms before they are merged. The standard
form is usually smaller than the simplified form of a spin Hamiltonian and of its powers, but
an operator such as a product of many `|0⟩⟨0|` grows exponentially.

The operators are independent of the Hilbert space: identities which hold only in the
Hilbert space (for example `|0⟩⟨0| + |1⟩⟨1| + |2⟩⟨2| = I` on a site of three states, which
spans two bits) are not used.
"""
canonicalize(op::NullOperator; tol::Real=0) = op

function canonicalize(op::PureOperator{S, BR}; tol::Real=Base.rtoldefault(real(S))) where {S, BR}
    return canonicalize(SumOperator{S, BR}([op]); tol=tol)
end

function canonicalize(op::SumOperator{S, BR}; tol::Real=Base.rtoldefault(real(S))) where {S, BR}
    T = typeof(zero(S) - one(S))
    terms = PureOperator{T, BR}[]
    for t in op.terms
        p0 = t.bitmask & ~t.bitrow & ~t.bitcol   # bits with |0⟩⟨0|
        sub = p0
        while true   # |0⟩⟨0| = I - |1⟩⟨1| on every bit of p0; sub: bits taking |1⟩⟨1|
            bm = t.bitmask & ~(p0 & ~sub)
            amp = isodd(count_ones(sub)) ? -T(t.amplitude) : T(t.amplitude)
            push!(terms, PureOperator{T, BR}(bm, t.bitrow | sub, t.bitcol | sub, amp))
            iszero(sub) && break
            sub = (sub - one(BR)) & p0
        end
    end
    return simplify(SumOperator{T, BR}(terms); tol=tol)
end
