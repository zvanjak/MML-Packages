#include <fourier/Spectrum.h>
#include <mml/algorithms/Fourier/FourierSpectrum.h>
#include <iostream>
#include <stdexcept>

void Docs_Demo_SpectrumLayering()
{
	using namespace MML;
	using namespace MML::Fourier;
	Vector<Real> signal(8);
	for (int i = 0; i < signal.size(); ++i) signal[i] = std::sin(2 * Constants::PI * i / signal.size());
	const Vector<Real> window(signal.size(), Real(1));
	const auto periodogram = PowerSpectrum::Compute(signal, window);
	const auto frequencies = FrequencyAxis(signal.size(), Real(80), FrequencyAxisLayout::OneSided);
	if (!IsNearlyEqual(periodogram[1], Real(2)) || frequencies.size() != periodogram.size())
		throw std::runtime_error("Native periodogram scaling or core frequency-axis mismatch");
	std::cout << "Undoubled periodogram bin at " << frequencies[1] << " Hz: " << periodogram[1] << '\n';
	const auto welch = PowerSpectrum::Welch(signal, 4, 2, Vector<Real>(4, Real(1)));
	const auto stft = Spectrogram::STFT(signal, 4, 2, Vector<Real>(4, Real(1)));
	const auto starts = Spectrogram::TimeAxis(stft.rows(), 2, Real(80));
	std::cout << "Welch bins: " << welch.size() << "; STFT frames/bins: "
	          << stft.rows() << '/' << stft.cols() << "; frame starts: " << starts << '\n';
	const auto db = PowerSpectrum::ToDB(Vector<Real>{0, 1, std::pow(Real(10), Real(-30))});
	if (!IsNearlyEqual(db[0], Real(-200)) || !IsNearlyEqual(db[2], Real(-300)))
		throw std::runtime_error("Native dB substitution policy changed");
	std::cout << "Nonpositive substitution and unfloored positive dB: " << db << '\n';
}
