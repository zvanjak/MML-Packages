///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        FunctionSpaces/DenseBVPSolver1D.h                                   ///
///  Description: Dense collocation BVP solver helpers in one dimension               ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see licenses/MML-Core-LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_DENSE_BVP_SOLVER_1D_H
#define MML_DENSE_BVP_SOLVER_1D_H

#include <mml_ext/core/FunctionSpaces/OperatorAssembly.h>
#include <mml_ext/core/FunctionSpaces/FunctionSpaceResult.h>

#include <mml/core/LinAlgEqSolvers/LinAlgDirect.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace MML::FunctionSpaces
{
	inline DenseBVPSolveResult1D SolveDenseCollocationBVP(const LinearDifferentialOperator1D& differentialOperator,
		const IRealFunction& rhsFunction,
		const TrialSpace1D& trialSpace,
		const BoundaryConditions1D& boundaryConditions)
	{
		try {
			Matrix<Real> systemMatrix = BuildCollocationMatrix(differentialOperator, trialSpace);
			Vector<Real> rhs(trialSpace.dimension());
			for (int index = 0; index < trialSpace.dimension(); ++index)
				rhs[index] = rhsFunction(trialSpace.node(index));

			boundaryConditions.validate(trialSpace.functionSpace());
			if (boundaryConditions.size() > trialSpace.dimension())
				throw FunctionSpaceInputError("SolveDenseCollocationBVP: more boundary conditions than collocation equations");

			// Each condition replaces the collocation equation at the node nearest to its location
			std::vector<bool> rowReplaced(static_cast<size_t>(trialSpace.dimension()), false);
			for (int index = 0; index < boundaryConditions.size(); ++index) {
				const int row = ApplyBoundaryRow(systemMatrix, rhs, trialSpace, boundaryConditions[index]);
				if (rowReplaced[static_cast<size_t>(row)])
					throw FunctionSpaceInputError("SolveDenseCollocationBVP: two boundary conditions map to the same collocation node (x = " +
						std::to_string(trialSpace.node(row)) + ")");
				rowReplaced[static_cast<size_t>(row)] = true;
			}

			LUSolver<Real> solver(systemMatrix);
			Vector<Real> coefficients = solver.Solve(rhs);

			// Residual of the system that was actually solved: ||A c - b||_inf
			Real residualNorm = static_cast<MML::Real>(0.0);
			for (int row = 0; row < trialSpace.dimension(); ++row) {
				Real applied = static_cast<MML::Real>(0.0);
				for (int column = 0; column < trialSpace.dimension(); ++column)
					applied += systemMatrix(row, column) * coefficients[column];
				residualNorm = std::max(residualNorm, std::abs(applied - rhs[row]));
			}

			FunctionExpansion1D solution(trialSpace, coefficients);
			return DenseBVPSolveResult1D::Completed(solution, residualNorm, boundaryConditions.size());
		}
		catch (const SingularMatrixError& e) {
			return DenseBVPSolveResult1D::Failure(AlgorithmStatus::SingularMatrix, e.what());
		}
		catch (const FunctionSpaceInputError& e) {
			return DenseBVPSolveResult1D::Failure(AlgorithmStatus::InvalidInput, e.what());
		}
		catch (const std::exception& e) {
			return DenseBVPSolveResult1D::Failure(AlgorithmStatus::AlgorithmSpecificFailure, e.what());
		}
	}
}

#endif // MML_DENSE_BVP_SOLVER_1D_H
