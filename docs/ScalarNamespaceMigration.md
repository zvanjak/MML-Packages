# Namespaced MML Scalars

Native packages consume `MML::Real` and `MML::Complex` from the canonical core
`mml/MMLTypeDefs.h`. `MML::Complex` is exactly `std::complex<MML::Real>`.
The global aliases, `REAL(...)` macro and global visualizer `GetEnv` are removed
without compatibility shims. Namespace qualification does not alter precision
selection: packages and core must still agree on one build-wide MML scalar type.

Use qualified names outside MML namespaces, or narrow local imports. Inside
`MML::Fourier`, `MML::Statistics` and other MML namespaces, normal unqualified
lookup continues to work. Replace old macro conversions with
`static_cast<MML::Real>(expression)` while retaining original literal suffixes.
No native public header injects scalar aliases into the global namespace.

The receiving namespace consumer deliberately declares its own global `Real`,
`Complex` and `GetEnv`, then calls compiled Fourier/statistics package code
through qualified MML APIs. It verifies no `REAL` macro is injected.

The vendored core is mechanically refreshed from the commit recorded in the
alignment plan; no snapshot file is edited by hand. The shared `TestPrecision.h`
is synchronized from MML rather than maintained as an independent variant.

Run `MML_DocsApp --scalar-namespace` for a no-GUI example using qualified package
types and local scalar imports. Its executable counterpart is
[docs_demo_scalar_namespace.cpp](../docs_demos/docs_demo_scalar_namespace.cpp).
