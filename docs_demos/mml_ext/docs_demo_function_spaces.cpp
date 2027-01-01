///////////////////////////////////////////////////////////////////////////////////////////
// docs_demo_function_spaces.cpp - Demonstrations for Function_spaces.md
//
// This file contains deterministic examples for the finite FunctionSpaces layer:
//   - L2 interval descriptors and weighted inner products
//   - modal projection into an orthogonal basis
//   - Chebyshev-Lobatto collocation nodes and derivative matrices
//   - dense BVP solve for a Poisson benchmark
//   - matrix-free finite-difference application
///////////////////////////////////////////////////////////////////////////////////////////

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <mml/MMLBase.h>
#include <mml_ext/core/FunctionSpaces.h>
#include <mml/core/OrthogonalBasis/LegendreBasis.h>

using namespace MML;
using namespace MML::FunctionSpaces;

namespace
{
	class DemoConstantFunction : public IRealFunction
	{
		Real _value;

	public:
		explicit DemoConstantFunction(Real value) : _value(value) { }
		Real operator()(Real) const override { return _value; }
	};

	class DemoLegendrePolynomial : public IRealFunction
	{
	public:
		Real operator()(Real x) const override
		{
			Real p2 = (static_cast<MML::Real>(3.0) * x * x - static_cast<MML::Real>(1.0)) / static_cast<MML::Real>(2.0);
			return static_cast<MML::Real>(1.0) + static_cast<MML::Real>(2.0) * x + static_cast<MML::Real>(3.0) * p2;
		}
	};

	class DemoPoissonRhs : public IRealFunction
	{
	public:
		Real operator()(Real x) const override
		{
			return Constants::PI * Constants::PI * std::sin(Constants::PI * x);
		}
	};
}

void Docs_Demo_FunctionSpaces()
{
	std::cout << "========================================\n";
	std::cout << "   FUNCTION SPACES DEMO\n";
	std::cout << "========================================\n\n";

	std::cout << "--- L2 interval and inner product ---\n";
	L2IntervalSpace l2(-static_cast<MML::Real>(1.0), static_cast<MML::Real>(1.0));
	DemoConstantFunction one(static_cast<MML::Real>(1.0));
	std::cout << "Domain: [" << l2.domainMin() << ", " << l2.domainMax() << "]\n";
	std::cout << "<1,1> = " << l2.innerProduct(one, one) << "\n\n";

	std::cout << "--- L2 projection into Legendre basis ---\n";
	LegendreBasis legendre;
	OrthogonalBasisTrialSpace1D legendreSpace(legendre, 3);
	DemoLegendrePolynomial polynomial;
	FunctionExpansion1D projection = ProjectL2(polynomial, legendreSpace);
	for (int i = 0; i < projection.dimension(); ++i)
		std::cout << "c[" << i << "] = " << std::setprecision(10) << projection.coefficients()[i] << "\n";
	std::cout << "u_N(0.25) = " << projection.evaluate(static_cast<MML::Real>(0.25)) << "\n\n";

	std::cout << "--- Chebyshev-Lobatto collocation ---\n";
	ChebyshevCollocationSpace1D cheb(-static_cast<MML::Real>(1.0), static_cast<MML::Real>(1.0), 8);
	std::cout << "Nodes:";
	for (int i = 0; i < cheb.nodeCount(); ++i)
		std::cout << " " << std::setprecision(5) << cheb.node(i);
	std::cout << "\n";
	std::cout << "D1(0,0) = " << cheb.firstDerivativeMatrix()(0, 0) << "\n\n";

	std::cout << "--- Dense BVP solve: -u'' = pi^2 sin(pi x) ---\n";
	DemoPoissonRhs rhs;
	auto L = LinearDifferentialOperator1D::SecondOrder(
		[](Real) { return -static_cast<MML::Real>(1.0); },
		[](Real) { return static_cast<MML::Real>(0.0); },
		[](Real) { return static_cast<MML::Real>(0.0); });
	BoundaryConditions1D bc{
		BoundaryCondition1D::Dirichlet(-static_cast<MML::Real>(1.0), static_cast<MML::Real>(0.0)),
		BoundaryCondition1D::Dirichlet(static_cast<MML::Real>(1.0), static_cast<MML::Real>(0.0))
	};
	auto solve = SolveDenseCollocationBVP(L, rhs, cheb, bc);
	if (!solve.success())
		throw std::runtime_error("FunctionSpaces BVP demo failed: " + to_string(solve.status));
	std::cout << "Solved: " << (solve.success() ? "yes" : "no") << " (status " << to_string(solve.status) << ")\n";
	if (solve.success()) {
		std::cout << "u_N(0.5) = " << solve.solution->evaluate(static_cast<MML::Real>(0.5)) << "\n";
		Real posed = CollocationResidualMaxNorm(*solve.solution, L, rhs, cheb, bc);
		std::cout << "posed-problem residual = " << posed << ", reported = " << solve.residual_norm << "\n\n";
	}

	std::cout << "--- Matrix-free finite-difference operator ---\n";
	DirichletSecondDerivativeOperator1D d2(3, static_cast<MML::Real>(0.25));
	Vector<Real> values{ static_cast<MML::Real>(1.0), static_cast<MML::Real>(2.0), static_cast<MML::Real>(1.0) };
	Vector<Real> applied = d2.apply(values);
	std::cout << "D2*[1,2,1] = [" << applied[0] << ", " << applied[1] << ", " << applied[2] << "]\n\n";
}
