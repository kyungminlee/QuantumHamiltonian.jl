# QuantumHamiltonian

## Overview

`QuantumHamiltonian.jl` is a tool for constructing quantum many-body Hamiltonians.
It uses Abelian quantum numbers as well as translation symmetry to reduce dimensions
of the Hilbert space and the corresponding matrix representation of the Hamiltonian.

A schematic for the structure of the package is the following:
```
                State
                  ↓
                Site
                  ↓
                HilbertSpace                        Operator
                  ↓                                   ↓
                HilbertSpaceRepresentation        → OperatorRepresentation
                  ↓                                   ↓
SymmetryGroup → ReducedHilbertSpaceRepresentation → ReducedOperatorRepresentation
```

The `HilbertSpace` and `Operator` implement the abstract
Hilbert spaces and operators, while the `...Representation`s implement the representations
of the Hilbert spaces as 𝐂ⁿ (or 𝐑ⁿ), and of operators as n×n matrices.

## Workflow

First you need to create a Hilbert space representation:
1. Define `State`s, and `Site`s
1. Define a `HilbertSpace`
2. Define `HilbertSpaceRepresentation` and construct basis set. You can use quantum numbers to select only the basis states within a given sector or sectors.
3. If there is space symmetry, translation or point or both, use that to define `ReducedHilbertSpaceRepresentation`

And then you can create operator representation using the Hilbert space representation from above:
1. Define `Operator`s
1. Create `OperatorRepresentation` or `ReducedOperatorRepresentation` using `HilbertSpaceRepresentation` or `ReducedHilbertSpaceRepresentation`
1. Use the representation matrix-free (it is an `AbstractMatrix`, and supports `*` and `mul!` with vectors), or convert it with `sparse` or `Matrix`, depending on what is more efficient

## Installation

The package is registered in [KyungminLeeRegistry](https://github.com/kyungminlee/KyungminLeeRegistry.jl).

```julia-repl
pkg> registry add https://github.com/kyungminlee/KyungminLeeRegistry.jl.git
pkg> add QuantumHamiltonian
```
