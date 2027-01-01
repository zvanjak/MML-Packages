#include <mml_ext/algorithms/Optimization/LinearProgramming.h>
#include <iostream>
#include <limits>
using namespace MML;

///////////////////////////////////////////////////////////////////////////////////////////
///                    LINEAR PROGRAMMING                                               ///
///////////////////////////////////////////////////////////////////////////////////////////

void Docs_Demo_Optimization_LinearProgramming()
{
	std::cout << "\n==========================================================================\n";
	std::cout << "Demo: Dense Linear Programming\n";
	std::cout << "==========================================================================\n";

	std::cout << "\nMaximize 3x + 2y subject to x + y <= 4, 2x + y <= 5, x,y >= 0.\n";

	Optimization::LinearProgram lp(2, "ProductionPlan");
	lp.SetVariableNames({ "x", "y" });
	lp.SetObjective({ static_cast<MML::Real>(3.0), static_cast<MML::Real>(2.0) }, Optimization::LPObjective::Maximize);
	lp.AddConstraint({ static_cast<MML::Real>(1.0), static_cast<MML::Real>(1.0) }, Optimization::LPConstraintType::LessEqual, static_cast<MML::Real>(4.0), "capacity1");
	lp.AddConstraint({ static_cast<MML::Real>(2.0), static_cast<MML::Real>(1.0) }, Optimization::LPConstraintType::LessEqual, static_cast<MML::Real>(5.0), "capacity2");

	Optimization::LinearProgrammingResult result = Optimization::SolveLP(lp);
	std::cout << "\nStatus: " << result.statusMessage() << std::endl;
	if (result.IsOptimal()) {
		std::cout << "  x = " << result.x[0] << std::endl;
		std::cout << "  y = " << result.x[1] << std::endl;
		std::cout << "  objective = " << result.objectiveValue << std::endl;
		std::cout << "  iterations = " << result.iterations << std::endl;
	}
}

void Docs_Demo_LP_Sensitivity()
{
	using namespace Optimization;
	LinearProgram lp(1);
	lp.SetObjective({2}, LPObjective::Maximize);
	lp.AddConstraint({1}, LPConstraintType::LessEqual, 3);
	lp.AddConstraint({1}, LPConstraintType::LessEqual, 5);
	const auto result = SolveLPWithSensitivity(lp);
	if (!result.IsOptimal() || result.rhsRanges[1].first != 3 ||
		result.rhsRanges[1].second != std::numeric_limits<Real>::infinity() ||
		result.dualValues[0] != 2 || result.dualValues[1] != 0)
		throw LinearProgrammingError("Sensitivity demo: wrong original RHS range or shadow price");
	std::cout << "Second RHS range: [" << result.rhsRanges[1].first << ", "
		<< result.rhsRanges[1].second << "]; shadow prices: "
		<< result.dualValues[0] << ", " << result.dualValues[1] << '\n';

	LinearProgram scaled(2);
	scaled.SetObjective({1, 1}, LPObjective::Maximize);
	scaled.AddConstraint({1, 0}, LPConstraintType::LessEqual, 2);
	scaled.AddConstraint({0, Real(1e-6)}, LPConstraintType::LessEqual, Real(3e-6));
	const auto conditioned = SolveLPWithSensitivity(scaled);
	if (!conditioned.IsOptimal() ||
		std::abs(conditioned.basisConditionNumber / Real(1e6) - 1) > Precision::DefaultToleranceStrict)
		throw LinearProgrammingError("Sensitivity demo: original basis condition was lost during pivoting");
	std::cout << "Original diag(1, 1e-6) basis condition: " << conditioned.basisConditionNumber << '\n';
}

void Docs_Demo_LP_Duality()
{
	using namespace Optimization;
	LinearProgram primal(1);
	primal.SetObjective({-1});
	primal.AddConstraint({1}, LPConstraintType::Equal, 2);
	LinearProgram dual = primal.Dual();
	LinearProgrammingResult result = SolveLP(dual);
	if (!result.IsOptimal())
		throw LinearProgrammingError("Duality demo: equality dual did not solve");
	Real multiplier = result.x[0] - result.x[1];
	std::cout << result.objectiveValue << " " << multiplier << '\n';
	if (std::abs(result.objectiveValue + 2) > Precision::DefaultToleranceStrict ||
		std::abs(multiplier + 1) > Precision::DefaultToleranceStrict)
		throw LinearProgrammingError("Duality demo: wrong equality multiplier or objective");

	for (const auto type : {LPConstraintType::LessEqual, LPConstraintType::GreaterEqual}) {
		LinearProgram inequality(1);
		inequality.SetObjective({1});
		inequality.AddConstraint({1}, type, 1);
		const auto p = SolveLP(inequality);
		const auto d = SolveLP(inequality.Dual());
		const Real expected = type == LPConstraintType::LessEqual ? Real(0) : Real(1);
		if (!p.IsOptimal() || !d.IsOptimal() ||
			std::abs(p.objectiveValue - expected) > Precision::DefaultToleranceStrict ||
			std::abs(d.objectiveValue - expected) > Precision::DefaultToleranceStrict)
			throw LinearProgrammingError("Duality demo: inequality primal/dual mismatch");
	}
	std::cout << "LP dual row signs, free multiplier coordinates and strong duality verified.\n";
}

void Docs_Demo_LP_ModelContracts()
{
	using namespace Optimization;
	LinearProgram invalid(1);
	invalid.SetObjective({1});
	invalid.AddConstraint({1}, LPConstraintType::LessEqual, std::numeric_limits<Real>::quiet_NaN());
	std::string error;
	if (invalid.Validate(error) || error.empty())
		throw LinearProgrammingError("Model demo: NaN RHS passed validation");
	std::cout << error << '\n';
	bool rejected = false;
	try {
		(void)SolveLP(invalid);
	} catch (const LinearProgrammingError&) {
		rejected = true;
	}
	if (!rejected)
		throw LinearProgrammingError("Model demo: solver accepted NaN RHS");

	LinearProgram valid(1);
	valid.SetObjective({1});
	valid.AddConstraint({-1}, LPConstraintType::LessEqual, -1);
	if (!valid.Validate(error) || !error.empty())
		throw LinearProgrammingError("Model demo: valid negative RHS failed validation");
	const auto result = SolveLP(valid);
	if (!result.IsOptimal() || std::abs(result.x[0] - 1) > Precision::DefaultToleranceStrict ||
		std::abs(result.objectiveValue - 1) > Precision::DefaultToleranceStrict)
		throw LinearProgrammingError("Model demo: normalized negative RHS gave a wrong optimum");
	std::cout << "LP finite-model validation and negative-RHS conversion verified.\n";
}

	// 5.3 Linear programming - production planning model
	void Cookbook_Recipe05_3_LinearProgramming(std::ostream& out)
	{
		// --- Setup: maximize profit 40*x + 30*y subject to resource limits
		Optimization::LinearProgram lp(2, "ProductionPlan");
		lp.SetVariableNames({ "standard", "premium" });
		lp.SetObjective({ 40.0, 30.0 }, Optimization::LPObjective::Maximize);
		lp.AddConstraint({ 2.0, 1.0 }, Optimization::LPConstraintType::LessEqual, 100.0, "machine-hours");
		lp.AddConstraint({ 1.0, 1.0 }, Optimization::LPConstraintType::LessEqual, 80.0, "assembly-hours");
		lp.AddConstraint({ 1.0, 0.0 }, Optimization::LPConstraintType::LessEqual, 40.0, "standard-demand");

		// --- Solve: dense full-tableau simplex; variables are nonnegative by default
		Optimization::LinearProgrammingResult result = Optimization::SolveLP(lp);

		out << "  [5.3] LP status: " << result.statusMessage();
		if (result.IsOptimal()) {
			out << ", standard = " << result.x[0]
			    << ", premium = " << result.x[1]
			    << ", profit = " << result.objectiveValue;
		}
		out << "\n";
	}


void Docs_Demo_Ext_LinearProgramming()
{
    Docs_Demo_Optimization_LinearProgramming();
    Docs_Demo_LP_Duality();
    Docs_Demo_LP_ModelContracts();
    Docs_Demo_LP_Sensitivity();
    Cookbook_Recipe05_3_LinearProgramming(std::cout);
}
