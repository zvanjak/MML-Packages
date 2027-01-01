# Geometry extension examples

## 2. Surfaces: extrinsic and intrinsic curvature

`MakeADSurface` implements the existing virtual tangent, normal, and
fundamental-form methods. Curvature and principal-direction consumers use
those methods. A degenerate AD surface normal throws `DomainError`.

The adapter also supplies an **induced metric jet**: metric values and their
first/second partials. `InducedMetric2D` consumes this capability for connections
and curvature, including through ordinary surface and metric base references.
This is a separate route from the second fundamental form; intrinsic curvature
is not silently obtained by calling the extrinsic curvature formula.

Runnable counterpart: `SurfaceExample`.

```cpp
auto sphere = AD::MakeADSurface([](auto u, auto w) {
    using std::sin;
    using std::cos;
    using S = decltype(u);
    return std::array<S, 3>{2 * sin(u) * cos(w), 2 * sin(u) * sin(w), 2 * cos(u)};
}, 0, Constants::PI, 0, 2 * Constants::PI);

Surfaces::ISurfaceCartesian& surface = sphere;
Real extrinsicK = surface.GaussianCurvature(0.8, 0.4);
Real intrinsicK = DifferentialGeometry::GaussianCurvatureIntrinsic(surface, 0.8, 0.4);
DifferentialGeometry::InducedMetric2D induced(surface);
Real scalarCurvature = induced.GetRicciScalar({0.8, 0.4});
std::cout << "Sphere: extrinsic K=" << extrinsicK << ", intrinsic K=" << intrinsicK
          << ", scalar curvature=" << scalarCurvature << '\n';
```

A radius-2 sphere has Gaussian curvature **1/4**, scalar curvature **1/2**,
and mean-curvature magnitude **1/2**. The signed mean curvature depends on the
parameterization's normal orientation.
The runnable `SurfaceExample` likewise compares the intrinsic curvature error
against the ordinary numerical surface-to-metric route:

```cpp
Surfaces::Sphere numerical(2);
Real numericalIntrinsicK = DifferentialGeometry::GaussianCurvatureIntrinsic(numerical, 0.8, 0.4);
std::cout << std::scientific << "Sphere intrinsic K absolute error: AD=" << std::abs(intrinsicK - Real(0.25))
          << ", finite differences=" << std::abs(numericalIntrinsicK - Real(0.25)) << std::defaultfloat << '\n';
```

Printed errors depend on the platform and derivative configuration. These are
comparisons at regular points, not a claim that AD always outperforms every
analytical formula or well-tuned stencil.

Extrinsic curvature needs second surface derivatives. Differentiating the
induced metric twice needs **third surface derivatives**; the nested AD route
handles those tangent derivatives too. Chart poles still require a different
regular parameterization. AD does not remove chart singularities.


## Includes for the moved surface example

```cpp
#include <mml/core/Derivation/ADAdapters.h>
#include <mml_ext/core/DifferentialGeometry/InducedMetric.h>
#include <mml/core/Fields/FieldOperations.h>
#include <mml/core/Integration/PathIntegration.h>
#include <array>
#include <cmath>
#include <iostream>
#include <type_traits>
using namespace MML;
```
