# News

## 0.20.5

* New `canonicalize(op; tol)`: the standard form of an operator, in which every `|0⟩⟨0|` of a
  bit is rewritten as `I - |1⟩⟨1|`. Unlike `simplify`, it is unique, so it detects
  that `σˣσˣ - 1` or `σ⁺σ⁻ + σ⁻σ⁺ - 1` is zero.
* `iszero(::SumOperator)` is exact: it is true when the operator is zero, not only when
  every amplitude is. `ishermitian`, `issymmetric` and `isinvariant` compare through
  `canonicalize`, so they no longer return `false` for operators which are equal but
  written differently.

## 0.20.3

* New `symmetry_projection(hsr, irrep_component)`: sparse matrix whose columns are an
  orthonormal basis of the sector of an irrep component. The amplitudes may be general, so
  it covers the irreps of a space group which are not monomial (LatticeTools 0.13.8), for
  which `symmetry_reduce` throws. The block of an invariant operator is
  `V' * sparse(represent(hsr, op)) * V`.
* Requires LatticeTools 0.13.8.

## 0.20.2

* `represent_array` and `represent_dict` are proper deprecations (`@deprecate`, warned
  with `--depwarn=yes`) in place of an unconditional warning. Use
  `represent(hs, binary_type, SortedIndexedVector)` and
  `represent(hs, binary_type, DictIndexedVector)`, or `represent(hs, basis_list, BT)`.
* Likewise `symmetry_reduce` with an array of `(operation, amplitude)` tuples warns through
  `Base.depwarn`.

## 0.20.1

* Resolved method ambiguities with Mods and Multisets: `//` takes `Real` and `Complex`
  divisors, and `-` between an operator and a `Number` or `UniformScaling`.
* With a single unsigned quantum number, an unsigned vector passed to `represent` is a
  basis list.
* Documented `tagtype`; tidied the examples.

## 0.20.0

### Breaking changes

* Removed the exports of the undefined names `get_iterator` and `make_symmetrizer`.

### Other changes

* Five-argument `mul!` for operator representations.
* `bitwidth(hs, isite)` throws a `BoundsError` for a site out of range.
* `simplify(::SumOperator; tol)` forwards `tol` to its terms.
* Every exported name has a docstring; the documentation builds without warnings.
* Removed commented-out code; fixed the examples and added `examples/Project.toml`.

## 0.19.1

* Symmetry reduction by a general space group, including nonsymmorphic ones (glide
  planes, screw axes) and irreps of any dimension: `symmetry_reduce(hsr, component)` with
  a component from `get_irrep_components(embed(lattice, ::SpaceSymmetry))` of
  LatticeTools 0.13.
* `isinvariant(hs, symbed, op)` accepts any symmetry embedding with `generator_elements`,
  including `SpaceSymmetryEmbedding`.
* New test of the spectra reduced by space groups against the full spectrum (chain with
  inversion on a bond, p2mg, p4gm, kagome with the origin at a site, P4₁, hcp, diamond,
  P2₁3).
* New example `spinhalf_shastry_sutherland.jl`.
* Requires LatticeTools 0.13.

## 0.19.0

### Breaking changes

* Removed the deprecated `HilbertSpaceSector`. Pass the quantum numbers to `represent`
  instead: `represent(hs, [qn])` or `represent(hs, [qn], UInt, DictIndexedVector)` in
  place of `represent(HilbertSpaceSector(hs, qn))`.

## 0.18.7

* `symmetry_reduce(hsr, irrep_component)` (and `symmetry_reduce_serial`,
  `symmetry_reduce_parallel`) with an irrep component of LatticeTools is a supported
  method again and no longer warns. The form that takes an array of
  `(operation, amplitude)` tuples stays deprecated.
* Reducing a `ReducedHilbertSpaceRepresentation` again now throws an `ArgumentError`.
  Nested reduction returned wrong results before (wrong dimensions, non-Hermitian
  matrices). To reduce by a larger group, reduce the unreduced representation by all of
  its operations at once, e.g. with a `SymmorphicIrrepComponent`.
* `get_basis_list` and `get_basis_iterator` for `ReducedHilbertSpaceRepresentation`
  (the representative basis states, in the order of the reduced basis).
* Examples `spinhalfsquare_small.jl` and `spinhalf_triangular.jl` called functions that
  do not exist; they now use `GlobalBitFlip` and the current reducer interface.
  `working.jl` used operator types that no longer exist; rewritten.
  The examples no longer use the deprecated `HilbertSpaceSector` and `represent_dict`.
* Compatible with LatticeTools 0.11 and 0.12.
* New test of the symmetry-reduced spectra against the full spectrum, including
  three-dimensional clusters (needs LatticeTools 0.12).
