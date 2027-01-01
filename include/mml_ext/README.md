# mml_ext — MML Extension Tree

Headers moved out of the MML core with the **Release 2.0 cull** (2026-09-26, epic
MinimalMathLibrary-ya0v), plus incubation code. The tree mirrors the MML directory
layout, and **all namespaces/guards are unchanged** — migrating from pre-2.0 MML is
just an include-path switch (`<mml/...>` → `<mml_ext/...>`).

`mml_ext` is MIT licensed, see [LICENSE.md](LICENSE.md). The other packages in this repository are not.

## Contents

**Exact/discrete arithmetic relocated from MML core (2026-11-13):**
`base/Combinatorics.h`, `base/NumberTheory.h` and `base/Rational.h` retain every
algorithm, API, namespace, guard and original MIT notice. Only internal moved-header
include prefixes change. `NumberTheory.h` still consumes core `mml/base/ExactInteger.h`;
checked integer helpers and integer factorials are not duplicated here.
All dedicated tests, mixed regression/tolerance cases and former single-header
arithmetic coverage live in `tests/mml_ext/`. Each header compiles independently;
`MML_Ext_Arithmetic_Consumer` links only `MML_Ext`, including exact field-matrix reuse.
Both docs apps accept headless `--exact-arithmetic`, running all six migrated examples.
See [ExactArithmeticCookbook.md](../../docs/mml_ext/ExactArithmeticCookbook.md)
for the preserved snippets and educational RSA warning.

| Header | Provides |
|---|---|
| `algorithms/Optimization/LinearProgramming.h` and `algorithms/Optimization/LP/` | Dense continuous LP models, tableau simplex, duality and sensitivity |
| `base/Algebra_base.h` and `base/Algebra/` | Finite groups/actions, permutations, modular arithmetic, exact polynomials/finite fields, representations and law checks |
| `algorithms/Graphs/GraphSpectral.h` | Laplacian eigenvalues, algebraic connectivity, degree/closeness/betweenness/eigenvector centrality, PageRank, density, clustering, diameter |
| `base/Graph.h`, `algorithms/GraphAlg.h` and `algorithms/Graphs/` | Adjacency-list graphs, traversal, shortest paths, connectivity, DAGs, spanning trees, flow, cuts and matching |
| `algorithms/Analyzers/FieldLineTracer.h` | Vector field line tracing for visualization (incubation) |
| `core/FunctionSpaces.h` and `core/FunctionSpaces/` | Finite function spaces, projection/interpolation, operator discretization and dense collocation BVP |

**Linear programming relocated from MML core (2026-11-13):** all six headers,
complete tests and mixed regression/result/tolerance cases, worked demos and cookbook
recipe retain their original implementations, namespaces, guards and MIT notices.
No core forwarding headers remain. Link `MML_Ext`; switch only LP includes to
`mml_ext/algorithms/Optimization/`. The native optimization package's revised simplex
implementation remains separate and consumes these canonical model types.
See [LinearProgramming.md](../../docs/mml_ext/LinearProgramming.md) and
[LinearProgrammingCookbook.md](../../docs/mml_ext/LinearProgrammingCookbook.md).
Both docs apps accept `--linear-programming` (headless). Each public header compiles
independently; `MML_Ext_LP_Consumer` links only `MML_Ext`.

**Full graph subsystem relocated from MML core (2026-11-13):** all eight headers,
their graph and contract tests, both historical edge-removal regression cases,
worked demos and all eight cookbook recipes now live here. Algorithm bodies,
namespaces, include guards and original MIT notices are preserved; only graph
include paths switch from `mml/` to `mml_ext/`. The existing spectral extension
now uses these canonical graph headers. No core forwarding headers remain.

Link `MML_Ext` and see [GraphAlgorithms.md](../../docs/mml_ext/GraphAlgorithms.md)
and [GraphCookbook.md](../../docs/mml_ext/GraphCookbook.md). Build either
`MML_Ext_DocsApp` or `MML_DocsApp` and run `--graphs` (no GUI).
Each graph header compiles independently, and `MML_Ext_Graph_Consumer` links only
`MML_Ext`.

**Discrete algebra relocated from MML core (2026-10-15):** the 17 moved component
headers retain their namespaces, guards and numerical implementations. The new
extension aggregate uses its own `MML_EXT_ALGEBRA_H` guard so it can coexist with
the relocated Lie-only `mml_ext/base/LieGroups_base.h`. Lie groups are also extensions; generic exact
field-matrix routines are reused from `mml/algorithms/MatrixAlg/FieldMatrixAlgorithms.h`,
not copied into this extension. Numerical `Polynom.h` is unrelated and stays core.
Original MIT notices remain intact.

Link `MML_Ext`, include `<mml_ext/base/Algebra_base.h>`, and run either docs executable
with `--discrete-algebra` for the worked demo and all six migrated cookbook recipes
(no GUI). See [DiscreteAlgebra.md](../../docs/mml_ext/DiscreteAlgebra.md) and
[DiscreteAlgebraCookbook.md](../../docs/mml_ext/DiscreteAlgebraCookbook.md).
Every component and the aggregate compile independently; a standalone consumer
links only `MML_Ext` and exercises the retained core algorithm dependency.

**Relocated from MML core (2026-10-15):** FunctionSpaces keeps its existing
`MML::FunctionSpaces` namespace and include guards; switch the include prefix to
`mml_ext/core/FunctionSpaces`. Function interfaces and orthogonal bases remain in
MML core. No old core forwarding header is retained. These moved headers preserve
their original MIT notices, referring to `licenses/MML-Core-LICENSE.md`.

Framework tests and cross-checks live in `tests/mml_ext/`. Every component header
is compiled independently, and a standalone consumer links only `MML_Ext`.
Documentation and executable examples are in
[Function_spaces.md](../../docs/mml_ext/Function_spaces.md) and
`docs_demos/mml_ext/docs_demo_function_spaces.cpp`. Build `MML_Ext_DocsApp` or
`MML_DocsApp` and run with `--function-spaces` (no GUI is launched).

**Relocated (2026-09-27):** the statistics headers (`StatisticsHypothesis`, `StatisticsConfidence`,
`StatisticsRank`) and the `RevisedSimplexSolver` LP engine were initially placed here by the cull,
but belong to their domain packages and have moved to `include/statistics/` and
`include/optimization/` respectively — each split into separate `.h`/`.cpp` per the package
convention. Only genuinely extension/incubation algorithms remain in `mml_ext`.

Note: MML core's `SimulatedAnnealing` was **retired** in the same cull — the canonical SA
lives in this repo at `include/optimization/SimulatedAnnealing.h`.

## Usage

Link the `MML_Ext` target (header-only INTERFACE, depends on `MML_Core`):

```cpp
#include <mml_ext/algorithms/Graphs/GraphSpectral.h>

// Spectral graph metrics: algebraic connectivity, centralities, PageRank, ...
```

Tests live in `tests/mml_ext/` (label `mml_ext`).


## Geometry dependency cluster

The lossless geometry move adds Lie groups, typed differential geometry, vector spaces,
Rank1Tensor and Geodesic. Original MML namespaces, include guards and algorithm bodies remain.
Use `mml_ext/` instead of `mml/` for moved headers and link only `MML_Ext`.
Filename exception: the former Lie-only `base/Algebra_base.h` is now `base/LieGroups_base.h`;
the existing finite/discrete `base/Algebra_base.h` keeps its complete body and guard;
only its Lie-group include path is retargeted. Both guards are unchanged.
CoordinateSingularities remains core at `mml/core/Fields/CoordinateSingularities.h`.
See `docs/mml_ext/GeometryCookbook.md`, `LieGroups.md`, `Typed_differential_forms.md`,
`Vector_spaces.md`, `Geodesic.md` and `GeometryAD.md`. Both `MML_DocsApp --geometry`
and `MML_Ext_DocsApp --geometry` run the transferred examples headlessly.
The standalone geometry consumer and every moved header link/compile using only `MML_Ext`.
