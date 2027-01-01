# Geometry extension examples

## Geometry Extension Modules

| Header | Role |
|--------|------|
| `mml_ext/base/DifferentialGeometry/DifferentialForm.h` | Pointwise differential forms and wedge products. |
| `mml_ext/base/DifferentialGeometry/Hodge.h` | Hodge star, orientation, and metric-derived cross product. |
| `mml_ext/core/DifferentialGeometry/Metric.h` | Typed metric value object plus `flat`/`sharp` musical maps. |
| `mml_ext/base/DifferentialGeometry/TypedFields.h` | Typed scalar/vector/form field interfaces. |
| `mml_ext/core/DifferentialGeometry/FieldOperations.h` | Exterior derivative, metric gradient, typed divergence/curl wrappers. |
| `mml_ext/core/DifferentialGeometry/InducedMetric.h` | Surface first fundamental form as a `MetricTensorField<2>`. |
| `mml_ext/core/DifferentialGeometry/FormIntegration.h` | One-form and two-form integration plus Green/Stokes residuals. |
| `mml_ext/core/DifferentialGeometry/Chart.h` | Single-chart embeddings, Jacobians, induced metrics, push-forward, pullback. |
| `mml_ext/core/DifferentialGeometry/Atlas.h` | Minimal same-frame chart collections and the two-chart stereographic unit sphere atlas. |
| `mml_ext/core/DifferentialGeometry/Frames.h` | Generalized Frenet frame and surface-curve Darboux frame helpers. |


## Organization Notes

- `mml/base/Geometry/` is now for concrete Euclidean geometry primitives.
- `mml_ext/base/DifferentialGeometry/` owns pointwise forms, metrics, frame tags, and typed field interfaces.
- `mml_ext/base/Algebra/LieGroups/` owns `SO2`, `SO3`, `SE2`, and `SE3`.
- `mml_ext/core/DifferentialGeometry/` owns runtime algorithms such as charts, induced metrics, form integration, and frame helpers.
- The old differential-form and Lie-group wrapper paths under `mml/base/Geometry/` have been removed; include the new physical homes directly.


### Surfaces And Intrinsic Geometry

**First Fundamental Form**: I = E du² + 2F du dv + G dv²
- Measures distances on surface
- Intrinsic geometry; exposed as `InducedMetric2D : MetricTensorField<2>`

**Second Fundamental Form**: II = L du² + 2M du dv + N dv²
- Measures curvature
- How surface bends in space

**Gaussian Curvature**: K = (LN - M²)/(EG - F²)
- Intrinsic (same for isometric surfaces)
- K > 0: Elliptic (sphere-like)
- K = 0: Parabolic (cylinder-like)
- K < 0: Hyperbolic (saddle-like)

**Mean Curvature**: H = (EN + GL - 2FM)/(2(EG - F²))
- Average of principal curvatures

**Intrinsic Gaussian Curvature**:

```cpp
Sphere sphere(1.0);
Real K = DifferentialGeometry::GaussianCurvatureIntrinsic(
    sphere, Constants::PI / 3.0, Constants::PI / 4.0);
```

The implementation computes intrinsic curvature through the induced metric and
`MetricTensorField<2>` curvature pipeline. Theorema Egregium tests compare it to
the existing extrinsic `surface.GaussianCurvature(u, w)` path.

**Surface Geodesics**:

```cpp
auto sol = DifferentialGeometry::IntegrateSurfaceGeodesicFixedStep(
    surface,
    VectorN<Real, 2>{u0, w0},
    VectorN<Real, 2>{du0, dw0},
    0.0,
    1.0,
    100);
```

This reuses `GeodesicEquationSystem<2>` with the surface's induced metric.


### Differential Forms And Stokes-Family Checks

Typed one-forms and two-forms can now be integrated directly:

```cpp
class RotationOneForm2D : public IFormField<2, 1, Cartesian2> {
public:
    Form1<2, Cartesian2> operator()(const Point<Real, 2, Cartesian2>& p) const override {
        Form1<2, Cartesian2> omega;
        omega.Component(0) = -0.5 * p[1];
        omega.Component(1) =  0.5 * p[0];
        return omega;
    }
};

RotationOneForm2D omega;
Real residual = DifferentialGeometry::GreenTheoremResidual(
    omega, 0.0, 1.0, 0.0, 1.0);
auto detailed = DifferentialGeometry::GreenTheoremResidualDetailed(
    omega, 0.0, 1.0, 0.0, 1.0);
std::cout << detailed.boundary.error_estimate << '\n';
std::cout << detailed.interior.error_estimated << '\n'; // false: fixed midpoint rule
```

Core helpers:

- `IntegrateOneForm(omega, curve, t0, t1)` computes `int_C omega`.
- `IntegrateTwoForm(omega, surface, u0, u1, w0, w1)` computes `int_S omega`.
- `GreenTheoremResidual(omega, x0, x1, y0, y1)` checks `int_boundary omega - int_region d omega`.
- `StokesResidual(omega, surface)` checks `int_boundary omega - int_surface d omega` for rectangular surface patches.

Each helper has a `Detailed` counterpart. One-form integrals use refined trapezoids;
rectangle boundaries sum the actual edge values, uncertainty estimates and work,
and retain any failed edge status. Plain-value helpers throw for unusable results
instead of accepting a failed component.

Two-form surface and rectangle integrals use **unchecked fixed midpoint rules**.
Their results are usable `Completed` values, with `converged=false`,
`error_estimated=false` and `error_estimate=NoEstimate`. For example, one midpoint
for `x*x dx wedge dy` on the unit square gives `0.25`, not the exact `1/3`;
increasing the grid improves the approximation but does not create an error estimate.

`GreenTheoremResidualDetailed` and `StokesResidualDetailed` return a
`FormTheoremResult`: its inherited integration result describes the difference,
while `boundary` and `interior` retain their individual diagnostics. An unchecked
interior makes the residual's total error unknown, even when the boundary has an
estimate. Thus a usable residual is not a certified theorem/accuracy check.
Reported uncertainty concerns quadrature only, not numerical tangent or exterior
derivative error.

Integration bounds must be finite, subdivision counts positive, and the cell count
must fit the integer evaluation counter. Curves and surfaces must declare domains
containing the requested interval/rectangle. Reversing a curve integral reverses
its orientation without reversing its declared domain. Curve derivative providers
take precedence; otherwise numerical tangents use in-domain stencils, including
one-sided quadratic stencils at closed endpoints. A positive `derivativeStep`
sets the fallback step (which may shrink to fit the domain); zero selects it
automatically. Nonfinite geometry, form components and weighted results are errors.
Exterior differentiation still requires the form to be defined in an ambient
neighborhood of each sample.

`function_evaluations` counts logical one-form integrands or midpoint form samples;
it excludes extra geometry and component samples used for numerical derivatives.
The theorem result sums boundary and interior counts on that same basis.
Inputs are borrowed only during the synchronous call; returned diagnostics own
their values. The example above and the one-cell accuracy witness run in
`MML_DocsApp --form-integration`.

Orientation convention for rectangular domains is counter-clockwise in parameter
space: bottom edge, right edge, top edge reversed, left edge reversed. For a
surface chart `r(u,w)`, the corresponding surface orientation follows
`partial_u r x partial_w r`.


### Charts And Frames

`FunctionChart<DomainN, AmbientN, DomainFrame, AmbientFrame>` adapts any
embedding `R^DomainN -> R^AmbientN` into a single coordinate patch:

```cpp
Sphere sphere(1.0);
DifferentialGeometry::FunctionChart<2, 3, Parameter2, Cartesian3> chart(sphere);
Point<Real, 2, Parameter2> q{Constants::PI / 3.0, Constants::PI / 4.0};

auto p = chart.map_point(q);
auto J = chart.jacobian(q);
auto g = chart.induced_metric(q);
```

Chart helpers support tangent push-forward and covector/form pullback. Atlas and
transition-map machinery starts deliberately small: `Atlas` stores homogeneous
charts with the same domain frame, explicit transition functions, and optional
validity predicates.

```cpp
auto atlas = DifferentialGeometry::MakeUnitSphereStereographicAtlas();
Point<Real, 2, Parameter2> north{1.5, 0.5};
auto south = atlas.transition(0, 1, north);
auto pNorth = atlas.chart(0).map_point(north);
auto pSouth = atlas.chart(1).map_point(south);
```

The built-in unit-sphere atlas uses north and south stereographic charts. It is
intended as a compact manifold testbed, not as full automatic atlas gluing.
Transition maps are registered explicitly and throw when the point is outside
the overlap, such as trying to transition a pole coordinate.

Frame helpers:

- `ComputeFrenetFrame<N>(curve, t)` gives tangent, principal normal, speed, and curvature for arbitrary-dimensional curves.
- `ComputeDarbouxFrame(surface, parameterCurve, t)` gives tangent, surface normal, tangent-normal, curvature vector, normal curvature, and geodesic curvature for curves on a surface.

`FrenetFrame::normal_defined` distinguishes a principal normal from its absence.
A regular straight curve returns its unit tangent, zero curvature, a zero normal,
and `normal_defined=false`; it is not a zero-speed failure. Nonzero speed and
acceleration are normalized with scaled/hypot arithmetic, and normal degeneracy
is tested relative to acceleration direction rather than absolute acceleration.
Slow or small regular parameterizations therefore do not lose their normal
solely because their derivatives are tiny.

Frame evaluation rejects nonfinite/out-of-domain parameters, negative/nonfinite
derivative steps, zero speed, and nonfinite derivative/arithmetic data. A zero
step selects provider derivatives when available, otherwise the default numerical
stencils; a positive step explicitly selects numerical differentiation. This does
not eliminate ordinary differentiation error or restore unrepresentable data.
Darboux frames reuse this curvature computation and normalize both surface-frame
directions rather than silently retaining zero vectors.

Runnable slow-circle check: `Docs_Demo_TypedFrameContracts` in
[docs_demo_diff_geometry.cpp](../../docs_demos/mml_ext/docs_demo_diff_geometry.cpp).
Build `MML_DocsApp` in Release and run `--geometry`.

For a great-circle equator on the unit sphere, `geodesicCurvature` is zero and
`abs(normalCurvature)` is one.


### Numerical And Singularity Guidance

- Avoid chart singularities in finite-difference tests, such as sphere poles or cylindrical axes.
- Prefer invariant checks (`K_intrinsic == K_extrinsic`, Green/Stokes residuals near zero) over isolated component checks.
- Use enough subdivisions for form integration; default midpoint surface integration is intended for smooth patches.
- Coordinate chart orientation matters. Reversing boundary order or swapping `(u,w)` changes signs.


### Focused Validation Tags

Use these focused tags while working on this subsystem:

```powershell
& .\build\tests\Release\MML_Tests.exe '[DifferentialGeometry],[DifferentialForms],[MetricTensor],[Geodesic],[TypedFields],[CoordinateMap]'
```

Most recent full quality gate for this roadmap:

```powershell
& .\build\tests\Release\MML_Tests.exe
```

---

