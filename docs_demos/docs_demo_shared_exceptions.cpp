#include <mml/MMLExceptions.h>
#include <fourier/Spectrum.h>
#include <statistics/TimeSeries.h>

#include <iostream>
#include <stdexcept>
#include <string>

void Docs_Demo_SharedExceptions()
{
	using namespace MML;
	bool fourierCaught = false, statisticsCaught = false;
	try {
		const auto unused = Fourier::PowerSpectrum::Compute(Vector<Real>{});
		(void)unused;
	} catch (const FourierError& error) {
		fourierCaught = true;
		const MMLException& shared = error;
		std::cout << "Native Fourier caught as core FourierError: " << shared.message() << '\n';
	}
	try {
		const auto unused = Statistics::TimeSeries::SimpleMovingAverage(Vector<Real>{}, 1);
		(void)unused;
	} catch (const StatisticsError& error) {
		statisticsCaught = true;
		const std::exception& standard = error;
		std::cout << "Native statistics caught as core StatisticsError: " << standard.what() << '\n';
	}
	if (!fourierCaught || !statisticsCaught)
		throw std::runtime_error("Native package exception identity check failed");
	const CurveFittingError fitting("shared fitting exception, no package redefinition");
	std::cout << fitting.message() << '\n';
}
