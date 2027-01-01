#include "test_data/parametric_curves_defs.h"
#include "test_data/parametric_surfaces_defs.h"
#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/MMLBase.h>

#include <mml/core/Curves.h>
#include <mml/core/Surfaces.h>
#include <mml/core/Integration/PathIntegration.h>
#include <mml_ext/core/DifferentialGeometry/Frames.h>
#include <mml_ext/core/DifferentialGeometry/FormIntegration.h>
#endif

#include "test_beds/parametric_curves_test_bed.h"

using namespace MML;
using namespace MML::Curves;
using namespace MML::Surfaces;

void Docs_Demo_FormIntegration()
{
	class RotationOneForm2D : public IFormField<2, 1, Cartesian2> {
	public:
		Form1<2, Cartesian2> operator()(const Point<Real, 2, Cartesian2>& p) const override {
			Form1<2, Cartesian2> omega;
			omega.Component(0) = -0.5 * p[1];
			omega.Component(1) =  0.5 * p[0];
			return omega;
		}
	};

	RotationOneForm2D omega;
	Real residual = DifferentialGeometry::GreenTheoremResidual(omega, 0.0, 1.0, 0.0, 1.0);
	auto detailed = DifferentialGeometry::GreenTheoremResidualDetailed(omega, 0.0, 1.0, 0.0, 1.0);
	std::cout << "Green residual: " << residual
		<< "; boundary error estimate: " << detailed.boundary.error_estimate
		<< "; interior error estimated: " << detailed.interior.error_estimated << '\n';
	if (std::abs(residual) > Precision::DefaultTolerance || !detailed.IsUsable() ||
		detailed.status != AlgorithmStatus::Completed || detailed.converged || detailed.error_estimated ||
		!detailed.boundary.error_estimated || detailed.interior.error_estimated)
		throw NumericalMethodError("Form integration demo: dishonest theorem residual diagnostics");

	struct QuadraticAreaForm : IFormField<2, 2, Cartesian2> {
		Form2<2, Cartesian2> operator()(const Point<Real, 2, Cartesian2>& p) const override {
			Form2<2, Cartesian2> area;
			area.SetAlternatingComponent(p[0] * p[0], 0, 1);
			return area;
		}
	} area;
	const auto coarse = DifferentialGeometry::IntegrateTwoFormOverRectangleDetailed(area, 0, 1, 0, 1, 1, 1);
	std::cout << "One-cell midpoint: " << coarse.value << "; exact: " << Real(1) / 3
		<< "; error estimated: " << coarse.error_estimated << '\n';
	if (coarse.value != Real(0.25) || coarse.status != AlgorithmStatus::Completed ||
		coarse.converged || coarse.error_estimated || !std::isnan(coarse.error_estimate))
		throw NumericalMethodError("Form integration demo: unchecked midpoint rule claimed accuracy");
}

void Docs_Demo_TypedFrameContracts()
{
	struct SlowCircle : IParametricCurve<2> {
		Real getMinT() const override { return Constants::NegInf; }
		Real getMaxT() const override { return Constants::PosInf; }
		VectorN<Real,2> operator()(Real t) const override { return {std::cos(Real(1e-8)*t),std::sin(Real(1e-8)*t)}; }
	} circle;
	const auto frame = DifferentialGeometry::ComputeFrenetFrame(circle, 0, Real(1e5));
	if (!frame.normal_defined || frame.normal[0] != -1 || frame.curvature <= 0)
		throw GeometryError("Typed frame demo - slow regular circle lost its principal normal");
	std::cout << "Slow circle: normal defined, curvature = " << frame.curvature << '\n';
}
void Docs_Demo_ExtDifferentialGeometry() { Docs_Demo_FormIntegration(); Docs_Demo_TypedFrameContracts(); }
