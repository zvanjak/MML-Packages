///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        FunctionSpaces/FunctionSpaceResult.h                                ///
///  Description: Diagnostic result types for function-space operations               ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see licenses/MML-Core-LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_FUNCTION_SPACE_RESULT_H
#define MML_FUNCTION_SPACE_RESULT_H

#include <mml_ext/core/FunctionSpaces/FunctionExpansion1D.h>
#include <mml/base/AlgorithmTypes.h>

#include <optional>
#include <string>
#include <utility>

namespace MML::FunctionSpaces
{
	struct FunctionSpaceOperationResult1D
	{
		std::optional<FunctionExpansion1D> expansion;
		AlgorithmStatus status = AlgorithmStatus::Success;
		std::string algorithm_name;
		std::string error_message;

		/// Usable payload: status is Success or Completed (RESULT_POLICY §2) and an expansion exists.
		bool success() const noexcept { return IsUsable(status) && expansion.has_value(); }

		/// Projection / interpolation are direct operations with no convergence criterion -> Completed.
		static FunctionSpaceOperationResult1D Completed(FunctionExpansion1D expansion, const std::string& algorithmName)
		{
			FunctionSpaceOperationResult1D result;
			result.expansion = std::move(expansion);
			result.status = AlgorithmStatus::Completed;
			result.algorithm_name = algorithmName;
			return result;
		}

		static FunctionSpaceOperationResult1D Failure(AlgorithmStatus status, const std::string& algorithmName, const std::string& message)
		{
			FunctionSpaceOperationResult1D result;
			result.status = status;
			result.algorithm_name = algorithmName;
			result.error_message = message;
			return result;
		}
	};

	struct DenseBVPSolveResult1D
	{
		std::optional<FunctionExpansion1D> solution;
		Real residual_norm = NoEstimate;   ///< ||A c - b||_inf of the solved collocation system; NoEstimate on failure
		AlgorithmStatus status = AlgorithmStatus::Success;
		std::string algorithm_name = "DenseBVPSolve1D";
		std::string error_message;
		int dimension = 0;
		int boundary_conditions_applied = 0;

		/// Usable payload: status is Success or Completed (RESULT_POLICY §2) and a solution exists.
		bool success() const noexcept { return IsUsable(status) && solution.has_value(); }

		/// Dense LU collocation solve: a direct method with a computed residual but no convergence
		/// criterion -> Completed, not Success (RESULT_POLICY §2).
		static DenseBVPSolveResult1D Completed(FunctionExpansion1D solution, Real residualNorm, int boundaryConditionCount)
		{
			DenseBVPSolveResult1D result;
			result.dimension = solution.dimension();
			result.solution = std::move(solution);
			result.residual_norm = residualNorm;
			result.status = AlgorithmStatus::Completed;
			result.boundary_conditions_applied = boundaryConditionCount;
			return result;
		}

		static DenseBVPSolveResult1D Failure(AlgorithmStatus status, const std::string& message)
		{
			DenseBVPSolveResult1D result;
			result.status = status;
			result.error_message = message;
			return result;
		}
	};
}

#endif // MML_FUNCTION_SPACE_RESULT_H
