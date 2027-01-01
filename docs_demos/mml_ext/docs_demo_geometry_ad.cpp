#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/core/Derivation/ADAdapters.h>
#include <mml/core/Derivation/ReverseAD.h>
#include <mml_ext/core/DifferentialGeometry/InducedMetric.h>
#include <mml/core/Fields/FieldOperations.h>
#include <mml/core/Integration/PathIntegration.h>
#endif
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <type_traits>


using namespace MML;
namespace {
	void Verify(Real actual, Real expected) {
		if (!IsNearlyEqual(actual, expected, Precision::DefaultTolerance))
			throw std::runtime_error("Automatic differentiation documentation example failed its reference check");
	}
	void SurfaceExample() {
		auto sphere = AD::MakeADSurface(
			[](auto u, auto w) {
				using std::sin;
				using std::cos;
				using S = decltype(u);
				return std::array<S, 3>{2 * sin(u) * cos(w), 2 * sin(u) * sin(w), 2 * cos(u)};
			},
			0, Constants::PI, 0, 2 * Constants::PI);

		Surfaces::ISurfaceCartesian& surface = sphere;
		Real extrinsicK = surface.GaussianCurvature(0.8, 0.4);
		Real intrinsicK = DifferentialGeometry::GaussianCurvatureIntrinsic(surface, 0.8, 0.4);
		DifferentialGeometry::InducedMetric2D induced(surface);
		Real scalarCurvature = induced.GetRicciScalar({0.8, 0.4});
		std::cout << "Sphere: extrinsic K=" << extrinsicK << ", intrinsic K=" << intrinsicK << ", scalar curvature=" << scalarCurvature << '\n';
		Verify(extrinsicK, Real(0.25));
		Verify(intrinsicK, Real(0.25));
		Verify(scalarCurvature, Real(0.5));
		Verify(std::abs(surface.MeanCurvature(0.8, 0.4)), Real(0.5));
		Surfaces::Sphere numerical(2);
		Real numericalIntrinsicK = DifferentialGeometry::GaussianCurvatureIntrinsic(numerical, 0.8, 0.4);
		std::cout << std::scientific << "Sphere intrinsic K absolute error: AD=" << std::abs(intrinsicK - Real(0.25))
							<< ", finite differences=" << std::abs(numericalIntrinsicK - Real(0.25)) << std::defaultfloat << '\n';
	}
}
void Docs_Demo_GeometryAD() { SurfaceExample(); }
