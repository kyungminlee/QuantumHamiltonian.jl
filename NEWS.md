# News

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
