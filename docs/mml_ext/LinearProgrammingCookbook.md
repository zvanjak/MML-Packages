# Linear programming cookbook

Run either package docs app with `--linear-programming` (headless).

### 5.3 Linear programming example

**Problem:** choose production amounts for two products to maximize profit subject to resource
constraints. Variables are nonnegative by default.

**Setup**

```cpp
#include <mml_ext/algorithms/Optimization/LinearProgramming.h>

Optimization::LinearProgram lp(2, "ProductionPlan");
lp.SetVariableNames({ "standard", "premium" });
lp.SetObjective({ 40.0, 30.0 }, Optimization::LPObjective::Maximize);

lp.AddConstraint({ 2.0, 1.0 }, Optimization::LPConstraintType::LessEqual,
                 100.0, "machine-hours");
lp.AddConstraint({ 1.0, 1.0 }, Optimization::LPConstraintType::LessEqual,
                 80.0, "assembly-hours");
lp.AddConstraint({ 1.0, 0.0 }, Optimization::LPConstraintType::LessEqual,
                 40.0, "standard-demand");
```

**Solve**

```cpp
Optimization::LinearProgrammingResult result = Optimization::SolveLP(lp);

if (result.IsOptimal()) {
    Real standard = result.x[0];
    Real premium = result.x[1];
    Real profit = result.objectiveValue;
}
```

For this model the optimum is 20 standard units and 60 premium units, with profit 2600. Slack
values, dual values, and reduced costs are available on `LinearProgrammingResult` for diagnostics.

**Notes**

- Dense LP examples are small by design; large production LPs usually need sparse/revised
  simplex tooling.
- Runnable version: `Cookbook_Recipe05_3_LinearProgramming()` in
  [docs_demo_linear_programming.cpp](../../docs_demos/mml_ext/docs_demo_linear_programming.cpp).

---
