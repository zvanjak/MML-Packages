# Geometry extension examples

### Geodesic Equation

`Geodesic.h` exposes the geodesic equation as a standard MML `IODESystem` with state layout:

```
(q^0, ..., q^(N-1), v^0, ..., v^(N-1))
```

where `v^i = dq^i/dlambda`. The right-hand side is:

```
dq^i/dlambda = v^i
dv^i/dlambda = -Gamma^i_jk(q) v^j v^k
```

Use `GeodesicEquationSystem<N>` when you want to pass the system to an existing MML ODE solver, or `IntegrateGeodesicFixedStep` for a convenience wrapper around `ODESystemFixedStepSolver`. Helper functions `MakeGeodesicState`, `GeodesicPositionFromState`, and `GeodesicVelocityFromState` convert between fixed-size geometric vectors and the dynamic ODE state vector.


### Parallel Transport

`ParallelTransportEquationSystem<N>` transports a contravariant vector along an `IParametricCurve<N>` using the connection from a metric tensor. The state layout is:

```
(V^0, ..., V^(N-1))
```

The right-hand side is:

```
dV^i/dlambda = -Gamma^i_jk(q(lambda)) qdot^j(lambda) V^k
```

The curve tangent `qdot(lambda)` is computed numerically with `Derivation::NDer4`. Use `IntegrateParallelTransportFixedStep` for a convenience wrapper around `ODESystemFixedStepSolver`, and `ParallelTransportVectorFromState` to unpack the final vector.

---


### Geodesic helpers

```cpp
#include <mml_ext/algorithms/Geodesic.h>

template<int N>
class GeodesicEquationSystem : public IODESystem;

template<int N>
Vector<Real> MakeGeodesicState(const VectorN<Real, N>& position,
                               const VectorN<Real, N>& velocity);

template<int N>
VectorN<Real, N> GeodesicPositionFromState(const Vector<Real>& state);

template<int N>
VectorN<Real, N> GeodesicVelocityFromState(const Vector<Real>& state);

template<int N>
ODESystemSolution IntegrateGeodesicFixedStep(
    const MetricTensorField<N>& metric,
    const VectorN<Real, N>& initialPosition,
    const VectorN<Real, N>& initialVelocity,
    Real lambdaStart,
    Real lambdaEnd,
    int numSteps,
    const IODESystemStepCalculator& stepCalculator = StepCalculators::RK4_Basic);

template<int N>
class ParallelTransportEquationSystem : public IODESystem;

template<int N>
Vector<Real> MakeParallelTransportState(const VectorN<Real, N>& vector);

template<int N>
VectorN<Real, N> ParallelTransportVectorFromState(const Vector<Real>& state);

template<int N>
ODESystemSolution IntegrateParallelTransportFixedStep(
    const MetricTensorField<N>& metric,
    const IParametricCurve<N>& curve,
    const VectorN<Real, N>& initialVector,
    Real lambdaStart,
    Real lambdaEnd,
    int numSteps,
    const IODESystemStepCalculator& stepCalculator = StepCalculators::RK4_Basic,
    Real curveDerivativeStep = PrecisionValues<Real>::DerivativeStepSize);
```

**Purpose**: Abstract base providing all metric tensor operations. Derived classes only need to implement `component(i,j,pos)`.

**Key Design**:
- Covariant metric g_ij computed directly from `component()`
- Contravariant metric g^ij computed by matrix inversion
- Virtual Christoffel dispatch: analytical built-ins, fourth-order numerical fallback for user metrics
- Covariant derivatives use Christoffel symbols for proper tensor transformation

---

## Geodesic Algorithm

`GeodesicEquationSystem<N>` turns the second-order geodesic equation into a first-order ODE system with state layout:

```text
(q^0, ..., q^(N-1), v^0, ..., v^(N-1))
```

The right-hand side is:

```text
dq^i/dlambda = v^i
dv^i/dlambda = -Gamma^i_jk(q) v^j v^k
```

Use `IntegrateGeodesicFixedStep` for a direct fixed-step RK integration. For Lorentzian geodesics, monitor `g(v,v)` during validation. A timelike proper-time parametrized geodesic should preserve `g(v,v) = -1` up to numerical error.

