# Spectrum Layering and Numerical Conventions

Core `mml/algorithms/Fourier/FourierSpectrum.h` owns transform-output utilities:
`Magnitude`, `MagnitudeSquared`, `Phase`, `UnwrapPhase`, `FrequencyAxis`,
`FFTShift`, and `IFFTShift`. `MagnitudeSquared` is raw squared coefficient
magnitude, with no window, sampling-rate or one-sided normalization.
The redundant core `Power` synonym is removed.

Native `fourier/Spectrum.h` owns periodograms, Welch averaging, STFT and power
spectrograms, frame timing and dB policy. Its duplicate
`PowerSpectrum::FrequencyAxis` is removed without a shim. Use the core frequency
axis with the **original transform length**, not the returned half-spectrum size.

```cpp
#include <fourier/Spectrum.h>
#include <mml/algorithms/Fourier/FourierSpectrum.h>

const auto periodogram = MML::Fourier::PowerSpectrum::Compute(signal, window);
const auto frequencies = MML::Fourier::FrequencyAxis(
    signal.size(), Real(80), MML::Fourier::FrequencyAxisLayout::OneSided);
```

The runnable demo supplies eight sine samples and a rectangular window.

## Existing Scaling Is Preserved

For windowed samples `xw[n] = x[n] w[n]`, the native periodogram is

`P[k] = |FFT(xw)[k]|^2 / sum(w[n]^2)`.

Only the nonnegative-frequency bins are returned. Interior bins are **not doubled**,
and there is no division by sampling rate. Therefore the output is not a fully
normalized one-sided PSD in power/Hz. An eight-sample unit sine on an exact bin
with a rectangular window produces `P[1] = 2`, not `4`. DC and Nyquist do not
receive extra factors. The native implementation consumes core `MagnitudeSquared`
and applies its own existing normalization.

Welch averages complete overlapping periodograms and omits incomplete trailing
segments. STFT retains raw windowed transform coefficients; its rows are complete
frames and its columns are nonnegative-frequency bins. `PowerSpectrogram` is raw
`|STFT|^2`, not the periodogram normalization and not density per Hz.

## Timing and dB Policy

`Spectrogram::TimeAxis` returns **frame-start** times `frame * hopSize / sampleRate`,
not frame centers. This documents existing behavior rather than shifting outputs.

`PowerSpectrum::ToDB` computes `10*log10(power/reference)` for positive values.
Nonpositive values are substituted with `-200 dB`; positive values are **not**
clamped to that level and may produce a value below `-200 dB`. The reference must
be positive. This is a package presentation policy, not a core transform helper.

## Validation and Runnable Documentation

The layering tests cover exact DC/Nyquist/interior scaling, window energy,
Welch averaging, frame shape/start times, core axes, raw power spectrograms and
the dB substitution distinction. No existing numerical tolerances are relaxed.

Run `MML_DocsApp --spectrum-layering`; the executable counterpart is
[docs_demo_spectrum_layering.cpp](../../docs_demos/docs_demo_spectrum_layering.cpp).
Native headers consume the canonical vendored core snapshot documented in the
alignment plan; no public companion repo or duplicate implementation is involved.
