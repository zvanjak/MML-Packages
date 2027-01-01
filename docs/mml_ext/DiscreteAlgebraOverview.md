# Computational Algebra And Symmetry

MML's algebra layer makes symmetry computational without attempting to become a full
computer algebra system. Algebraic value types, finite algorithms, and symmetry
operations live in `mml_ext/base/Algebra/` and link through `MML_Ext`.

## Entry Points

```cpp
#include <mml_ext/base/Algebra_base.h>
```

The implemented capability includes:

- permutations, finite groups, $C_n$, and $D_n$;
- orbits, stabilizers, Burnside counting, Cayley tables, and conjugacy classes;
- exact modular rings, prime fields, polynomials, and $GF(p^n)$;
- representations, characters, invariant projections, and group averaging;
- core $SO(2)$, $SO(3)$, $SE(2)$, and $SE(3)$ through the MML dependency.

All compositions use `compose(left, right)`, with `right` applied first for
transformations. Exact structures use exact equality; numerical algorithms expose
tolerance or equality policies.

## Worked Demo

`Docs_Demo_Algebra()` in [the extension demo](../../docs_demos/mml_ext/docs_demo_algebra.cpp) demonstrates:

1. cyclic and dihedral groups;
2. polygon orbits and stabilizers;
3. binary-necklace counting with Burnside's lemma;
4. an $SO(3)$ axis-angle rotation;

Build it through the normal examples gate:

```powershell
cmake --build build-Release --config Release --target MML_DocsApp MML_Ext_DocsApp --parallel
& .\build-Release\docs_demos\Release\MML_DocsApp.exe --discrete-algebra
```

Detailed API conventions and examples are in [DiscreteAlgebra.md](DiscreteAlgebra.md).

## Boundaries

- Named space-group databases, lattice reduction, and large computational-group
  algorithms remain out of scope.
- Numerical `Polynom` remains the interpolation/calculus type; exact
  `Algebra::Polynomial` serves finite algebra.
- Lie and rigid-motion types integrate with typed points and tangent vectors while
  remaining independent of Core coordinate-map machinery.
- Cayley graph and interpolation-frame data are renderer-neutral; visualization tools
  may serialize them without introducing visualization dependencies into Base/Core.