# Geometry extension examples

### 15.4 Compute a Frenet frame

**Problem:** compute the moving trihedron of a 3D curve: tangent $T$, principal normal $N$, and
binormal $B$.

**Setup**

```cpp
#include <mml_ext/core/DifferentialGeometry/Frames.h>

Curves::HelixCurve helix(1.5, 0.4);
Real t = 1.0;
```

**Solve**

```cpp
Vector3Cartesian tangent, normal, binormal;
helix.getMovingTrihedron(t, tangent, normal, binormal);

auto frame = DifferentialGeometry::ComputeFrenetFrame<3>(helix, t);
Real speed = frame.speed;
Real curvature = frame.curvature;
```

`getMovingTrihedron` is the curve-class convenience API. `ComputeFrenetFrame` works from the
generic `IParametricCurve<N>` interface and also reports speed and curvature. Avoid points where
curve speed is zero; the Frenet frame is undefined at singular parameters.


## Recipe 22: Differential geometry and geodesics

> **The "coordinates to curvature" thread, finale** — Recipe 21 showed that spherical
> coordinates only *pretended* to be curved. Now meet a space that is **truly** curved — the
> surface of a sphere — and find out what "straight" and "parallel" mean when you live on it.

### 22.1 The sphere's induced metric and the Theorema Egregium

A 2D creature on a sphere of radius R can measure its world's metric — induced from the
embedding — and from the metric *alone* compute the Gaussian curvature. It never needs to
see the third dimension (Gauss's **Theorema Egregium**):

```cpp
#include <mml_ext/algorithms/Geodesic.h>     // brings InducedMetric2D + geodesic integrators

Surfaces::Sphere sphere(2.0);            // R = 2, parametrized by (theta, phi)
DifferentialGeometry::InducedMetric2D g(sphere);

VectorN<Real, 2> pos{ Constants::PI / 3, 0.5 };    // theta = 60 deg
Tensor2<2> g_ij = g(pos);                // diag(R^2, R^2 sin^2 theta) = diag(4, 3)

Real K = DifferentialGeometry::GaussianCurvatureIntrinsic(g, pos);
// K = 0.24989  (exact 1/R^2 = 0.25) - real curvature, no coordinates can remove it
```

### 22.2 Geodesics: the great circles

A geodesic is the straightest possible path — d²qⁱ/dλ² = −Γⁱⱼₖ q̇ʲq̇ᵏ, integrated by
`IntegrateGeodesicFixedStep`. Launch from the equator of a unit sphere heading north-east at
unit speed; the path is a great circle, and after arc length 2π it must come home:

```cpp
Surfaces::Sphere sphere(1.0);
DifferentialGeometry::InducedMetric2D metric(sphere);

VectorN<Real, 2> pos0{ Constants::PI / 2, 0.0 };               // on the equator
VectorN<Real, 2> vel0{ -1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0) };  // NE, |v|_g = 1

auto sol = IntegrateGeodesicFixedStep<2>(metric, pos0, vel0, 0.0, 2 * Constants::PI, 2000);

auto end = sol.getXValuesAtEnd();        // (theta, phi, vtheta, vphi)
// theta = 1.5707960 (pi/2), phi = 6.2831854 (2 pi): back at the start point
// |v|_g^2 = 1.0000001: geodesics preserve speed - this is why planes fly great circles
```

### 22.3 Finale — holonomy: parallel transport remembers curvature

Carry a vector around the 60° latitude circle, keeping it as parallel as the surface allows
(`IntegrateParallelTransportFixedStep`). On a flat sheet it would come home unchanged. On
the sphere it comes home **rotated** — by exactly the curvature enclosed (Gauss-Bonnet:
α = K × cap area = 2π(1 − cos 60°) = **π**):

```cpp
const Real theta0 = Constants::PI / 3;             // the 60-deg colatitude circle
ParametricCurveFromStdFunc<2> latitude(std::function<VectorN<Real, 2>(Real)>(
    [theta0](Real t) { return VectorN<Real, 2>{ theta0, t }; }));

VectorN<Real, 2> V0{ 1.0, 0.0 };                   // unit vector pointing south

auto sol = IntegrateParallelTransportFixedStep<2>(metric, latitude, V0, 0.0, 2 * Constants::PI, 2000);
auto Vend = sol.getXValuesAtEnd();
// Vend = (-1.0000000, -0.0000000): the vector came home ANTIPARALLEL

// measure the rotation angle with the metric inner product:
// cos(angle) = g(V0, Vend) / (|V0| |Vend|)  ->  angle = 3.14159262  (= pi, Gauss-Bonnet)
```

The vector was never rotated locally — every step kept it maximally parallel. The rotation
is the curvature of the enclosed cap, made visible. *This* is the difference between
Recipe 21.4's flat space in curvy coordinates and a genuinely curved world.

**Notes**

- `InducedMetric2D` works for any `Surfaces::ISurfaceCartesian` (torus, Möbius strip, ...);
  `IntegrateSurfaceGeodesicFixedStep` is the one-call convenience for surfaces.
- Avoid coordinate singularities of the parametrization (the sphere's poles): Christoffel
  symbols blow up there even though the surface itself is perfectly regular.
- The same `GeodesicEquationSystem` machinery works for any `MetricTensorField<N>` — including
  Lorentzian metrics (`MetricTensorMinkowski`), where geodesics are free-fall world lines.
- Runnable version: `Cookbook_Recipe22_DifferentialGeometry()` in
  [docs_demos_cookbook.cpp](../../docs_demos/mml_ext/docs_demo_geometry_cookbook.cpp).

---

