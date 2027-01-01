# FunctionSpaces Extension

The finite FunctionSpaces and collocation BVP framework is owned by
**MML-Packages**, under `include/mml_ext/core/FunctionSpaces/`.
It was relocated from MML core without changing numerical implementations,
namespaces, include guards, or public signatures.

MML core still owns function interfaces, function wrappers, orthogonal bases,
integration, matrices and dense solvers. The extension depends on those primitives;
core does not depend on the extension.

## Includes and Linking

Link `MML_Ext` (also `MML::Ext`), a header-only INTERFACE target depending on
`MML_Core`. Include either the aggregate or individual component headers:

```cpp
#include <mml_ext/core/FunctionSpaces.h>
#include <mml/core/OrthogonalBasis/LegendreBasis.h>

using namespace MML;
using namespace MML::FunctionSpaces;
```

Migration is an include-path switch from `mml/core/FunctionSpaces` to
`mml_ext/core/FunctionSpaces`. No core forwarding headers or namespace aliases
are provided, and the framework is no longer bundled in the core single header.
Moved headers preserve their original MIT notices and reference
`licenses/MML-Core-LICENSE.md`.

## Current Components

| Component | Role |
|-----------|------|
| `FunctionSpace1D`, `L2IntervalSpace`, `WeightedL2IntervalSpace` | Domains, weights and inner products |
| `TrialSpace1D`, `OrthogonalBasisTrialSpace1D` | Finite bases and optional derivative/node capabilities |
| `FunctionExpansion1D`, `FunctionSpaceOperationResult1D` | Coefficient-based functions and result reporting |
| `ProjectL2`, `Interpolate`, `TryInterpolate` | Projection and nodal interpolation |
| `ChebyshevCollocationSpace1D` | Lobatto nodes, interpolation and differentiation matrices |
| `LinearDifferentialOperator1D`, operator assembly | Differential expressions mapped to matrices |
| `BoundaryCondition1D`, `BoundaryConditions1D` | Dirichlet, Neumann and Robin descriptors |
| `SolveDenseCollocationBVP`, `DenseBVPSolveResult1D` | Dense collocation solution and diagnostics |
| `LinearOperator`, `DirichletSecondDerivativeOperator1D` | Matrix-free finite-difference application |

Trial spaces must outlive expansions and solver results that refer to them.

## Projection and Differentiation

The runnable demo defines a polynomial function `polynomial`, then projects it
into a Legendre trial space:

```cpp
LegendreBasis legendre;
OrthogonalBasisTrialSpace1D legendreSpace(legendre, 3);
FunctionExpansion1D projection = ProjectL2(polynomial, legendreSpace);
Real value = projection.evaluate(Real(0.25));
```

The collocation implementation retains its existing differentiation matrices:

```cpp
ChebyshevCollocationSpace1D cheb(-Real(1), Real(1), 8);
Real endpointEntry = cheb.firstDerivativeMatrix()(0, 0);
```

Resolved Chebyshev modes, interval scaling, endpoint derivatives and Neumann/Robin
boundary behavior are checked in the migrated extension tests.

## Dense Boundary-Value Problems

The demo's `rhs` represents `pi^2 sin(pi*x)`. Its differential operator and
boundary conditions are:

```cpp
auto L = LinearDifferentialOperator1D::SecondOrder(
    [](Real) { return -Real(1); },
    [](Real) { return Real(0); },
    [](Real) { return Real(0); });
BoundaryConditions1D bc{
    BoundaryCondition1D::Dirichlet(-Real(1), Real(0)),
    BoundaryCondition1D::Dirichlet(Real(1), Real(0))};
auto solve = SolveDenseCollocationBVP(L, rhs, cheb, bc);
```

Check `solve.success()` before accessing its optional solution. The runnable
demo throws if the solve fails rather than presenting failure as a successful
example. Boundary rows are selected by each condition's location, not by the
order in which conditions are supplied. Conditions mapping to the same node are
rejected. The reported residual is the max norm of the assembled system actually
solved, including imposed boundary rows.

```cpp
Real value = solve.solution->evaluate(Real(0.5));
Real posed = CollocationResidualMaxNorm(*solve.solution, L, rhs, cheb, bc);
```

The matrix-free example is also retained:

```cpp
DirichletSecondDerivativeOperator1D d2(3, Real(0.25));
Vector<Real> values{Real(1), Real(2), Real(1)};
Vector<Real> applied = d2.apply(values);
```

## Verification and Runnable Documentation

- `tests/mml_ext/function_spaces_tests.cpp` contains the migrated framework tests.
- `function_spaces_contract_tests.cpp` retains the cross-repository result-honesty
  and Chebyshev differentiation identity regressions.
- Every public header is compiled in its own translation unit.
- `function_spaces_consumer.cpp` links only `MML_Ext`, independent of domain packages.

All examples above have runnable counterparts in
[docs_demo_function_spaces.cpp](../../docs_demos/mml_ext/docs_demo_function_spaces.cpp).
Build `MML_Ext_DocsApp` or `MML_DocsApp`, then run with `--function-spaces`.
This selector does not open a visualizer.

## Scope and Future Work

This relocation adds no new algorithm family. Native PDE-package integration,
sparse operator assembly, Sturm-Liouville/generalized eigenproblems and
multidimensional tensor-product spaces are separate future work, not implemented
APIs promised by this page.

Further work should reuse MML's sparse matrices, iterative solvers, typed geometry
and existing coefficient/vector storage rather than duplicating them. The original
core roadmap remains a historical design reference; executable documentation here
describes only the implemented and tested extension.
