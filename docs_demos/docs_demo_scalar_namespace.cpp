#include <mml/MMLTypeDefs.h>
#include <fourier/Spectrum.h>
#include <statistics/TimeSeries.h>

#include <iostream>
#include <stdexcept>

void Docs_Demo_ScalarNamespace()
{
	MML::Vector<MML::Real> data(8, MML::Real(1));
	const auto spectrum = MML::Fourier::PowerSpectrum::Compute(data, MML::Vector<MML::Real>(8, MML::Real(1)));
	const auto average = MML::Statistics::TimeSeries::SimpleMovingAverage(data, 2);
	if (!MML::IsNearlyEqual(spectrum[0], MML::Real(8)) || average.size() != 7)
		throw std::runtime_error("Namespaced native package scalar regression");
	{
		using MML::Real;
		using MML::Complex;
		const Complex local(Real(3), Real(4));
		std::cout << "Native packages, locally imported Complex: " << local << '\n';
	}
	std::cout << "Qualified native periodogram DC: " << spectrum[0] << '\n';
}
