# Shared Algorithm Exception Ownership

`FourierError`, `StatisticsError`, and `CurveFittingError` are canonical MML core
types centralized in `mml/MMLExceptions.h`. Native packages include the same definitions; they do not
declare duplicates or forwarding aliases.

| Type | Canonical header | Standard base |
|------|------------------|---------------|
| `MML::FourierError` | `mml/MMLExceptions.h` | `std::invalid_argument` |
| `MML::StatisticsError` | `mml/MMLExceptions.h` | `std::runtime_error` |
| `MML::CurveFittingError` | `mml/MMLExceptions.h` | `std::invalid_argument` |

The root header defines all three types directly. The separate domain-exception
headers are removed with no forwarding files. Native public headers include
`mml/MMLExceptions.h` explicitly where they expose these shared contracts.

Core still implements FFT, basic statistics and fitting. Keeping their shared
exception contracts in core avoids an invalid core-to-package
dependency. The classes retain explicit string constructors, existing names,
standard inheritance, and the `MMLException` marker/message contract.

The runnable example catches failures raised inside compiled native package code:

```cpp
#include <mml/MMLExceptions.h>
#include <fourier/Spectrum.h>

try {
    const auto unused = MML::Fourier::PowerSpectrum::Compute(MML::Vector<Real>{});
    (void)unused;
} catch (const MML::FourierError& error) {
    const MML::MMLException& shared = error;
    std::cout << shared.message() << '\n';
}
```

Statistics failures raised by native `TimeSeries` similarly match
`MML::StatisticsError` from core, including catches through `std::exception` or
`MMLException`. No inheritance or error-class change is part of this relocation.

Build `MML_DocsApp` and run `--exception-ownership`; its source is
[docs_demo_shared_exceptions.cpp](../docs_demos/docs_demo_shared_exceptions.cpp).
Verification includes isolated public-header compilation, tests for core/native
throwing paths, and a standalone consumer linked against the compiled Fourier and
Statistics packages. The vendored core is mechanically refreshed from the exact
commit recorded in the alignment plan, never hand-edited.
