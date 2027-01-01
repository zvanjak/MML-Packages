# Geometry extension examples

### Inverse-Dependent Geometry

The typed `Metric` implementation is now in
`mml_ext/core/DifferentialGeometry/Metric.h`, not the base value layer. Base Hodge
templates refer to the metric type without pulling in inversion algorithms.
Include the core metric header when constructing a metric.

```cpp
#include <mml_ext/core/DifferentialGeometry/Metric.h>
#include <mml_ext/base/DifferentialGeometry/FrameTags.h>

const Metric<2, Cartesian2> metric(fixed);
```

The singularity-policy inverse helper is in `mml/algorithms/MatrixSingularity.h`.
It preserves the existing policies and catches only singular-matrix failures;
invalid/nonfinite inputs are not silently replaced by sentinels.

