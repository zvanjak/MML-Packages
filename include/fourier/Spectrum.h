///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Spectrum.h                                                          ///
///  Description: Power spectrum estimation and spectral analysis                     ///
///               Window-normalized periodograms, Welch averaging, and STFT            ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MML-Packages License (see LICENSE.md)            ///
///               Copyright (c) 2024-2026 Zvonimir Vanjak                                       ///
///                                                     ///
///////////////////////////////////////////////////////////////////////////////////////////

#if !defined MML_SPECTRUM_H
#define MML_SPECTRUM_H

#include <mml/MMLExceptions.h>
#include "mml/mml_export.h"

#include "base/Vector/Vector.h"
#include "base/Matrix/Matrix.h"

#include <mml/algorithms/Fourier/Fourier.h>
#include <mml/algorithms/Fourier/FourierRealFFT.h>
#include <mml/algorithms/Fourier/FourierSpectrum.h>
#include <mml/algorithms/Fourier/FourierWindowing.h>

#include <cmath>
#include <stdexcept>

namespace MML::Fourier 
{
	///////////////////////////////////////////////////////////////////////////////////////////
	// PowerSpectrum - Window-normalized, undoubled nonnegative-frequency periodograms
	//
	// PURPOSE:
	//   Compute power spectrum (squared magnitude of FFT) for signal analysis.
	//   Estimates how signal power distributes across frequency components.
	//
	// METHODS:
	//   1. Periodogram: |FFT(x*w)[k]|² / sum(w[n]²), not density per Hz
	//   2. Welch: Averaged periodogram with overlapping segments (reduces variance)
	//
	// APPLICATIONS:
	//   - Identify dominant frequencies in signals
	//   - Noise analysis and characterization
	//   - System identification
	//   - Vibration analysis
	//
	// REFERENCE: Numerical Recipes spectrum.h, Welch (1967)
	///////////////////////////////////////////////////////////////////////////////////////////
	class MML_FOURIER_API PowerSpectrum {
	public:
		///////////////////////////////////////////////////////////////////////////////////////////
		// Compute - Simple periodogram (direct FFT method)
		//
		// INPUT:
		//   - data: Time-domain signal (real-valued)
		//   - window: Window function (optional, default = Hann)
		//            If empty, Hann window of data.size() is used
		//
		// OUTPUT:
		//   - Window-normalized periodogram: P[k] = |Xw[k]|² / sum(w[n]²)
		//   - Length: N/2 + 1 (DC to Nyquist frequency)
		//
		// NOTES:
		//   - Returns only positive frequencies (real signal -> symmetric spectrum)
		//   - DC component at index 0, Nyquist at index N/2
//   - Interior bins are NOT doubled; output is NOT density per Hz
		//   - For two-sided spectrum, use FFT directly
		///////////////////////////////////////////////////////////////////////////////////////////
		static Vector<Real> Compute(const Vector<Real>& data, const Vector<Real>& window = Vector<Real>());

		///////////////////////////////////////////////////////////////////////////////////////////
		// Welch - Averaged periodogram method (reduced variance)
		//
		// INPUT:
		//   - data: Time-domain signal (real-valued)
		//   - segmentSize: Length of each segment (should be power of 2)
		//   - overlap: Number of overlapping samples between segments
		//   - window: Window function (optional, default = Hann)
		//
		// OUTPUT:
		//   - Averaged power spectrum with reduced variance
		//   - Length: segmentSize/2 + 1
		//
		// ALGORITHM:
		//   1. Divide signal into overlapping segments
		//   2. Apply window to each segment
		//   3. Compute periodogram for each segment
		//   4. Average all periodograms
		//
		// BENEFITS:
		//   - Reduced variance compared to simple periodogram
		//   - Trade-off: Reduced frequency resolution (shorter segments)
		//   - Typical overlap: 50% (segmentSize/2)
		//
		// EXAMPLE:
		//   auto spectrum = PowerSpectrum::Welch(signal, 1024, 512);
		//   // 1024-point segments with 50% overlap
		///////////////////////////////////////////////////////////////////////////////////////////
		static Vector<Real> Welch(const Vector<Real>& data, int segmentSize, int overlap, const Vector<Real>& window = Vector<Real>());

		///////////////////////////////////////////////////////////////////////////////////////////
		// ToDB - Convert power to decibels
		//
		// INPUT:
		//   - power: Power spectrum (linear scale)
		//   - reference: Reference power level (default = 1.0)
		//
		// OUTPUT:
		//   - Power in dB: 10 * log₁₀(power / reference)
		//
		// NOTES:
		//   - Common references:
		//     * 1.0 for normalized power
		//     * Maximum power value for relative dB
		//   - Zero/negative values map to -200 dB; positive values are not floored
		///////////////////////////////////////////////////////////////////////////////////////////
		static Vector<Real> ToDB(const Vector<Real>& power, Real reference = 1.0) {
			FourierValidation::ValidatePositive(reference, "reference", "PowerSpectrum::ToDB");

			int n = power.size();
			Vector<Real> dB(n);
			const Real minDB = -200.0; // Practical floor for dB

			for (int i = 0; i < n; i++) {
				if (power[i] > 0) {
					dB[i] = 10.0 * std::log10(power[i] / reference);
				} else {
					dB[i] = minDB;
				}
			}

			return dB;
		}
	};

	///////////////////////////////////////////////////////////////////////////////////////////
	// Spectrogram - Short-Time Fourier Transform (STFT)
	//
	// PURPOSE:
	//   Compute time-frequency representation of signal.
	//   Shows how frequency content changes over time.
	//
	// ALGORITHM:
	//   1. Slide window across signal
	//   2. Compute FFT at each window position
	//   3. Stack results to create 2D time-frequency matrix
	//
	// APPLICATIONS:
	//   - Audio analysis (speech, music)
	//   - Transient detection
	//   - Time-varying system analysis
	//   - Chirp and modulated signal analysis
	//
	// REFERENCE: Numerical Recipes, Spectral analysis texts
	///////////////////////////////////////////////////////////////////////////////////////////
	class MML_FOURIER_API Spectrogram {
	public:
		///////////////////////////////////////////////////////////////////////////////////////////
		// STFT - Short-Time Fourier Transform
		//
		// INPUT:
		//   - data: Time-domain signal (real-valued)
		//   - windowSize: FFT window size (should be power of 2)
		//   - hopSize: Number of samples to advance between windows
		//   - window: Window function (optional, default = Hann)
		//
		// OUTPUT:
		//   - Matrix of complex spectra: rows = time frames, cols = frequency bins
		//   - Rows: Number of time windows
		//   - Cols: windowSize/2 + 1 (positive frequencies only)
		//
		// NOTES:
		//   - Typical overlap: 50-75% (hopSize = windowSize/4 to windowSize/2)
		//   - Time resolution: hopSize / sampleRate
		//   - Frequency resolution: sampleRate / windowSize
		//   - Trade-off: Larger window = better frequency res, worse time res
		///////////////////////////////////////////////////////////////////////////////////////////
		static Matrix<Complex> STFT(const Vector<Real>& data, int windowSize, int hopSize, const Vector<Real>& window = Vector<Real>());

		///////////////////////////////////////////////////////////////////////////////////////////
		// PowerSpectrogram - Magnitude-squared STFT (power over time-frequency)
		//
		// INPUT:
		//   - data: Time-domain signal
		//   - windowSize, hopSize: Same as STFT
		//
		// OUTPUT:
		//   - Matrix of power values: |STFT|²
		//   - Suitable for visualization (log scale recommended)
		///////////////////////////////////////////////////////////////////////////////////////////
		static Matrix<Real> PowerSpectrogram(const Vector<Real>& data, int windowSize, int hopSize) {
			Matrix<Complex> stft = STFT(data, windowSize, hopSize);

			int numFrames = stft.rows();
			int numFreqs = stft.cols();
			Matrix<Real> power(numFrames, numFreqs);

			for (int i = 0; i < numFrames; i++) {
				for (int j = 0; j < numFreqs; j++) {
					power(i, j) = std::norm(stft(i, j));
				}
			}

			return power;
		}

		///////////////////////////////////////////////////////////////////////////////////////////
		// TimeAxis - Generate time axis for spectrogram
		//
		// INPUT:
		//   - numFrames: Number of time frames in spectrogram
		//   - hopSize: Hop size used in STFT
		//   - sampleRate: Sampling rate in Hz
		//
		// OUTPUT:
		//   - Time values in seconds for each frame start
		///////////////////////////////////////////////////////////////////////////////////////////
		static Vector<Real> TimeAxis(int numFrames, int hopSize, Real sampleRate) {
			FourierValidation::ValidatePositiveSize(numFrames, "numFrames", "Spectrogram::TimeAxis");
			FourierValidation::ValidatePositiveSize(hopSize, "hopSize", "Spectrogram::TimeAxis");
			FourierValidation::ValidatePositive(sampleRate, "sampleRate", "Spectrogram::TimeAxis");

			Vector<Real> times(numFrames);
			for (int i = 0; i < numFrames; i++) {
				times[i] = (i * hopSize) / sampleRate;
			}

			return times;
		}
	};

} // namespace MML::Fourier
#endif // MML_SPECTRUM_H
