# Operator

`QuantumHamiltonian.jl` uses operators in the "projector" representation.


## Operator Types

### NullOperator

A [`NullOperator`](@ref), as the name suggests, represents a null operator.
It contains no fields, and is thus a singleton.

### PureOperator

A [`PureOperator`](@ref) represents an operator of the following form:
```math
\hat{O} = \alpha \hat{P}_1 \otimes \hat{P}_2 \otimes \ldots \otimes \hat{P}_N
```
where $\alpha$ is a complex number, and $\hat{P}_i$ is either identity, or projection ``|rᵢ⟩⟨cᵢ|``.
It serves as a building block for all the operators used for the construction of the representation of the operators.


Internally, [`PureOperator`](@ref) has fields `bitmask`, `bitrow`, `bitcol`, and `amplitude`.
The `bitmask` marks whether the $\hat{P}_i$ is identity or projection:
If the bitmask for site `i` is unset, then $\hat{P}_i$ is an identity operator;
if it is set, then $\hat{P}_{i}$ is a projection.
The fields `bitrow` and `bitcol` can contain information on rᵢ and cᵢ:
They can contain nonzero bit-field only at sites with nonzero `bitmask`.

### SumOperator

A [`SumOperator`](@ref) represents a sum of [`PureOperator`](@ref).
The scalar types of the [`PureOperator`](@ref)s are required to be the same.
While a [`SumOperator`](@ref) can be constructed from the [`PureOperator`](@ref)s,
it can also be constructed using additions/subtractions (See [Binary Operations](@ref Binary-Operations)).

## Mathematical Operations for Operators

### Unary Operations

Unary operations `+` and `-` are defined for the operators.
These simply act on the overall amplitude of the operators.
`+` does not do anything and simply returns the original operator, while `-` changes sign only.
The type of the resulting operator, is therefore the same as the original operator.
There is one exception: when acting `-` on an operator whose scalar type is `Bool`, the resulting type has scalar type `Int`.


In addition to `+` and `-`, functions `real` and `imag` are also defined for the operators.
Depending on the scalar type, the resulting operator has a different type:

|    .     |  N  | PR | PC | SR | SC |
|:--------:|:---:|:--:|:--:|:--:|:--:|
|  `real`  |  N  | PR | PR | SR | SR |
|  `imag`  |  N  | N  | PR | N  | SR |

- N: [`NullOperator`](@ref)
- PR: [`PureOperator`](@ref) with real scalar type
- PC: [`PureOperator`](@ref) with complex scalar type
- SR: [`SumOperator`](@ref) with real scalar type
- SC: [`SumOperator`](@ref) with complex scalar type

### [Binary Operations](@id Binary-Operations)

Binary operations are also defined for the operators.
Since [`PureOperator`](@ref)s are closed under multiplication,
while product of [`NullOperator`](@ref) and any operator is always [`NullOperator`](@ref),
we get the following multiplication table

| `*`    | N | P | S |
|:------:|:-:|:-:|:-:|
| N      | N | N | N |
| P      | N | P | S |
| S      | N | S | S |

- N: [`NullOperator`](@ref), P: [`PureOperator`](@ref), S: [`SumOperator`](@ref)

Additions or subtractions of two [`PureOperator`](@ref)s, on the other hand, produce
[`SumOperator`](@ref)s

|`+`/`-` | N | P | S |
|:------:|:-:|:-:|:-:|
| N      | N | P | S |
| P      | P | S | S |
| S      | S | S | S |

## Simplification and Standard Form

[`simplify`](@ref) sorts the terms, merges the terms with the same bit pattern, and drops the
terms whose amplitudes are zero within a tolerance. It does not use the identity
`|0⟩⟨0| + |1⟩⟨1| = I` of a bit, so different operators of its output may be equal:
`simplify(σˣσˣ - 1)` is not [`NullOperator`](@ref).

[`canonicalize`](@ref) rewrites every `|0⟩⟨0|` of a bit as `I - |1⟩⟨1|` before it simplifies.
The resulting standard form is unique: two operators are equal exactly when their standard
forms are, and an operator is zero exactly when its standard form is
[`NullOperator`](@ref). `iszero`, `ishermitian`, `issymmetric` and [`isinvariant`](@ref) use
it. A term with `k` factors `|0⟩⟨0|` expands to `2^k` terms; for spin Hamiltonians and their
powers the standard form is nevertheless usually the smaller one.

```julia
σ(i, j) = pauli_matrix(hs, i, j)
simplify(σ(1, :x) * σ(1, :x) - 1)       # three terms
canonicalize(σ(1, :x) * σ(1, :x) - 1)   # NullOperator()
iszero(σ(1, :+) * σ(1, :-) + σ(1, :-) * σ(1, :+) - 1)   # true
```

`==` compares the terms as they are stored; compare `canonicalize(a) == canonicalize(b)`, or
test `iszero(a - b)`, for the equality of the operators.
