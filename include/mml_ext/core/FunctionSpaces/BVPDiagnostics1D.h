///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        FunctionSpaces/BVPDiagnostics1D.h                                   ///
///  Description: Diagnostics and sampling helpers for one-dimensional BVP results    ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see licenses/MML-Core-LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_BVP_DIAGNOSTICS_1D_H
#define MML_BVP_DIAGNOSTICS_1D_H

#include <mml_ext/core/FunctionSpaces/DenseBVPSolver1D.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace MML::FunctionSpaces
{
	inline Vector<Real> SampleExpansion(const FunctionExpansion1D& expansion, const Vector<Real>& points)
	{
		Vector<Real> values(points.size());
		for (int index = 0; index < points.size(); ++index)
			values[index] = expansion.evaluate(points[index]);
		return values;
	}

	inline Vector<Real> UniformSamplePoints(const FunctionSpace1D& space, int pointCount)
	{
		if (pointCount <= 0)
			throw FunctionSpaceInputError("UniformSamplePoints: point count must be positive");

		Vector<Real> points(pointCount);
		if (pointCount == 1) {
			points[0] = (space.domainMin() + space.domainMax()) / static_cast<MML::Real>(2.0);
			return points;
		}

		for (int index = 0; index < pointCount; ++index)
			points[index] = space.domainMin() + space.domainLength() * static_cast<Real>(index) / static_cast<Real>(pointCount - 1);
		return points;
	}

	/// Max-norm of the PDE residual L u - f over ALL collocation nodes, boundary nodes included.
	/// @note At nodes that carry a boundary condition the PDE was never imposed, so this value
	///       mixes two different things; prefer the overload that takes the boundary conditions.
	inline Real CollocationResidualMaxNorm(const FunctionExpansion1D& expansion,
		const LinearDifferentialOperator1D& differentialOperator,
		const IRealFunction& rhsFunction,
		const TrialSpace1D& trialSpace)
	{
		Matrix<Real> operatorMatrix = BuildCollocationMatrix(differentialOperator, trialSpace);
		Real maxResidual = static_cast<MML::Real>(0.0);
		for (int row = 0; row < trialSpace.dimension(); ++row) {
			Real applied = static_cast<MML::Real>(0.0);
			for (int column = 0; column < trialSpace.dimension(); ++column)
				applied += operatorMatrix(row, column) * expansion.coefficients()[column];
			Real residual = applied - rhsFunction(trialSpace.node(row));
			maxResidual = std::max(maxResidual, std::abs(residual));
		}
		return maxResidual;
	}

	/// Max-norm of the residual of the problem that was actually posed: the PDE residual at the
	/// interior collocation nodes plus |B u - g| for every boundary condition (at its own node).
	inline Real CollocationResidualMaxNorm(const FunctionExpansion1D& expansion,
		const LinearDifferentialOperator1D& differentialOperator,
		const IRealFunction& rhsFunction,
		const TrialSpace1D& trialSpace,
		const BoundaryConditions1D& boundaryConditions)
	{
		Matrix<Real> operatorMatrix = BuildCollocationMatrix(differentialOperator, trialSpace);
		const Vector<Real>& c = expansion.coefficients();

		std::vector<bool> boundaryRow(static_cast<size_t>(trialSpace.dimension()), false);
		Real maxResidual = static_cast<MML::Real>(0.0);
		for (int index = 0; index < boundaryConditions.size(); ++index) {
			const BoundaryCondition1D& condition = boundaryConditions[index];
			boundaryRow[static_cast<size_t>(CollocationRowForLocation(trialSpace, condition.location))] = true;
			const Vector<Real> row = condition.row(trialSpace);
			Real applied = static_cast<MML::Real>(0.0);
			for (int column = 0; column < trialSpace.dimension(); ++column)
				applied += row[column] * c[column];
			maxResidual = std::max(maxResidual, std::abs(applied - condition.value));
		}

		for (int row = 0; row < trialSpace.dimension(); ++row) {
			if (boundaryRow[static_cast<size_t>(row)])
				continue;
			Real applied = static_cast<MML::Real>(0.0);
			for (int column = 0; column < trialSpace.dimension(); ++column)
				applied += operatorMatrix(row, column) * c[column];
			maxResidual = std::max(maxResidual, std::abs(applied - rhsFunction(trialSpace.node(row))));
		}
		return maxResidual;
	}
}

#endif // MML_BVP_DIAGNOSTICS_1D_H
