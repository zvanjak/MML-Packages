#include <mml/algorithms/MatrixAlg/MatrixInversion.h>
#include <mml/algorithms/MatrixSingularity.h>
#include <mml_ext/core/DifferentialGeometry/Metric.h>
#include <mml_ext/base/DifferentialGeometry/FrameTags.h>
#include <mml/tools/ConsolePrinter.h>
#include <iostream>
#include <sstream>
#include <stdexcept>

void Docs_Demo_GeometryInversion()
{
	using namespace MML;
	MatrixNM<Real, 2, 2> fixed{2, 0, 0, 4};
	const auto fixedInverse = MatrixAlg::Inverse(fixed);
	const Metric<2, Cartesian2> metric(fixed);
	if (!IsNearlyEqual(metric.contravariantComponents()(1, 1), fixedInverse(1, 1)))
		throw std::runtime_error("Typed metric inversion regression");
}
