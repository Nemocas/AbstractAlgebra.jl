# Introduction

AbstractAlgebra provides exact linear algebra over a wide range of rings,
including the integers, finite fields, polynomial rings and residue rings.
Unlike Julia's standard linear algebra functionality, matrices are not
restricted to numerical coefficient domains.

Matrices in AbstractAlgebra belong to parent objects. Rectangular
$m \times n$ matrices are elements of matrix spaces, while square
$n \times n$ matrices may additionally be constructed as elements of matrix
algebras, where matrix multiplication gives them the structure of a ring.

The matrix functionality includes standard arithmetic, linear solving,
elementary row and column operations, determinants, inverses, kernels,
characteristic and minimal polynomials, and various decompositions and
canonical forms. Additional specialised algorithms are available over
suitable base rings, such as Hermite and Smith normal forms over Euclidean
domains and Popov forms over polynomial rings.

The following sections describe how to construct matrices, access and modify
their entries, compute with them, and use the parent objects associated to
matrices.

## Printing

By default, every entry of a matrix is printed. Printing zero entries as `.`
makes the structure of sparse matrices easier to see. This is off by default
and can be switched on for the current session, or permanently via
Preferences.jl by omitting `temporary = true`.

```jldoctest
julia> M = identity_matrix(ZZ, 3)
[1   0   0]
[0   1   0]
[0   0   1]

julia> old = allow_zero_dots(true; temporary = true);

julia> M
[1   .   .]
[.   1   .]
[.   .   1]

julia> allow_zero_dots(old; temporary = true);
```

```@docs
allow_zero_dots
is_zero_dots_allowed
with_zero_dots
```
