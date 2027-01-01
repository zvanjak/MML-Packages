# Geometry migration

MML-Packages is the home of the Lie groups moved from MML core,
typed geometry, forms/frames/charts, vector spaces, Rank1Tensor and Geodesic.
Link `MML_Ext` and change their `mml/` includes to `mml_ext/`.
No namespaces, guards, algorithms, test bodies or assertions were changed.

Filename exception: former core `base/Algebra_base.h` is `base/LieGroups_base.h`
to avoid overwriting the pre-existing finite/discrete umbrella. Both original guards remain.
The similarly named demo entry point is `Docs_Demo_LieGroups`, avoiding the existing
finite-algebra demo's `Docs_Demo_Algebra`.

CoordinateSingularities remains core at `mml/core/Fields/CoordinateSingularities.h`.
Legacy field calculus, MetricTensor, coordinate transforms, Curves, Surfaces, vector
types, higher-rank tensors and ExactInteger remain core. No core forwarding shims exist.
FunctionSpaces and finite algebra now import extension Basis/VectorSpaces directly.

Both `MML_DocsApp --geometry` and `MML_Ext_DocsApp --geometry` run the transferred
recipes and typed-form/vector-space examples headlessly.
See GeometryCookbook.md, LieGroups.md, Typed_differential_forms.md, Vector_spaces.md,
Geodesic.md, GeometryAD.md and GeometryMetric.md in this directory.

The MML core copy in `libs/mml` is an exact copy of a released MML version and is never edited by hand.
