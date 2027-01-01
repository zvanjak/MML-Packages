///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        FunctionSpaces/ChebyshevCollocationSpace1D.h                        ///
///  Description: Chebyshev-Lobatto collocation trial spaces in one dimension         ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see licenses/MML-Core-LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_CHEBYSHEV_COLLOCATION_SPACE_1D_H
#define MML_CHEBYSHEV_COLLOCATION_SPACE_1D_H

#include <mml_ext/core/FunctionSpaces/TrialSpace1D.h>

#include <mml/base/ChebyshevPolynom.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/Vector/Vector.h>

#include <cmath>

namespace MML::FunctionSpaces
{
	class ChebyshevCollocationSpace1D : public TrialSpace1D
	{
		L2IntervalSpace _space;
		int _dimension;
		Vector<Real> _nodes;

		static Vector<Real> BuildLobattoNodes(Real min, Real max, int dimension)
		{
			if (dimension < 2)
				throw FunctionSpaceInputError("ChebyshevCollocationSpace1D: dimension must be at least 2");

			L2IntervalSpace space(min, max);
			Vector<Real> nodes(dimension);
			for (int index = 0; index < dimension; ++index) {
				Real theta = Constants::PI * static_cast<Real>(dimension - 1 - index) / static_cast<Real>(dimension - 1);
				Real xi = std::cos(theta);
				nodes[index] = (space.domainMin() + space.domainMax()) / static_cast<MML::Real>(2.0) + (space.domainLength() / static_cast<MML::Real>(2.0)) * xi;
			}
			return nodes;
		}

	public:
		ChebyshevCollocationSpace1D(Real min, Real max, int dimension)
			: _space(min, max), _dimension(dimension), _nodes(BuildLobattoNodes(min, max, dimension))
		{
		}

		const FunctionSpace1D& functionSpace() const noexcept override { return _space; }
		int dimension() const noexcept override { return _dimension; }
		bool hasNodes() const noexcept override { return true; }
		int nodeCount() const noexcept override { return _dimension; }

		Real node(int nodeIndex) const override
		{
			validateNodeIndex(nodeIndex, "ChebyshevCollocationSpace1D::node");
			return _nodes[nodeIndex];
		}

		const Vector<Real>& nodes() const noexcept { return _nodes; }

		Real basisValue(int basisIndex, Real x) const override
		{
			validateBasisIndex(basisIndex, "ChebyshevCollocationSpace1D::basisValue");
			Real xi = (static_cast<MML::Real>(2.0) * x - functionSpace().domainMin() - functionSpace().domainMax()) / functionSpace().domainLength();
			return ChebyshevT(basisIndex, xi);
		}

		/// First and second derivatives of the basis T_k(xi(x)) are available, which is what
		/// Neumann / Robin boundary rows and second-order operators need.
		bool hasBasisDerivative(int order = 1) const noexcept override { return order >= 0 && order <= 2; }

		/// d^order/dx^order T_k(xi(x)) for order in {0, 1, 2}, via the Chebyshev derivative
		/// recurrences T'_{k+1} = 2 T_k + 2 xi T'_k - T'_{k-1}, T''_{k+1} = 4 T'_k + 2 xi T''_k - T''_{k-1}
		/// (stable and valid at xi = +-1, unlike the U_{k-1} closed form) and the chain-rule factor (2/L)^order.
		/// Until analysis v4 (MinimalMathLibrary-wewi.1.17) this space had no basisDerivative, so
		/// Neumann and Robin boundary conditions threw.
		Real basisDerivative(int basisIndex, int order, Real x) const override
		{
			validateBasisIndex(basisIndex, "ChebyshevCollocationSpace1D::basisDerivative");
			validateDerivativeOrder(order, "ChebyshevCollocationSpace1D::basisDerivative");
			if (order == 0)
				return basisValue(basisIndex, x);
			if (order > 2)
				throw FunctionSpaceError("ChebyshevCollocationSpace1D::basisDerivative: only derivative orders 0, 1, 2 are available");

			const Real scale = static_cast<MML::Real>(2.0) / functionSpace().domainLength();
			const Real xi = (static_cast<MML::Real>(2.0) * x - functionSpace().domainMin() - functionSpace().domainMax()) / functionSpace().domainLength();

			// T, T', T'' for k = 0 and k = 1, then march up
			Real tPrev = static_cast<MML::Real>(1.0), tCurr = xi;                 // T_0, T_1
			Real dPrev = static_cast<MML::Real>(0.0), dCurr = static_cast<MML::Real>(1.0);          // T_0', T_1'
			Real ddPrev = static_cast<MML::Real>(0.0), ddCurr = static_cast<MML::Real>(0.0);        // T_0'', T_1''
			if (basisIndex == 0)
				return static_cast<MML::Real>(0.0);
			for (int k = 1; k < basisIndex; ++k) {
				const Real tNext = static_cast<MML::Real>(2.0) * xi * tCurr - tPrev;
				const Real dNext = static_cast<MML::Real>(2.0) * tCurr + static_cast<MML::Real>(2.0) * xi * dCurr - dPrev;
				const Real ddNext = static_cast<MML::Real>(4.0) * dCurr + static_cast<MML::Real>(2.0) * xi * ddCurr - ddPrev;
				tPrev = tCurr; tCurr = tNext;
				dPrev = dCurr; dCurr = dNext;
				ddPrev = ddCurr; ddCurr = ddNext;
			}
			return order == 1 ? dCurr * scale : ddCurr * scale * scale;
		}

		Matrix<Real> firstDerivativeMatrix() const
		{
			Matrix<Real> result(_dimension, _dimension);
			const int n = _dimension - 1;
			const Real scale = static_cast<MML::Real>(2.0) / functionSpace().domainLength();

			for (int row = 0; row < _dimension; ++row) {
				int descendingRow = n - row;
				Real xRow = std::cos(Constants::PI * static_cast<Real>(descendingRow) / static_cast<Real>(n));
				Real cRow = (descendingRow == 0 || descendingRow == n) ? static_cast<MML::Real>(2.0) : static_cast<MML::Real>(1.0);
				if (descendingRow % 2 != 0)
					cRow = -cRow;

				for (int column = 0; column < _dimension; ++column) {
					int descendingColumn = n - column;
					Real xColumn = std::cos(Constants::PI * static_cast<Real>(descendingColumn) / static_cast<Real>(n));
					Real cColumn = (descendingColumn == 0 || descendingColumn == n) ? static_cast<MML::Real>(2.0) : static_cast<MML::Real>(1.0);
					if (descendingColumn % 2 != 0)
						cColumn = -cColumn;

					if (row != column)
						result(row, column) = scale * (cRow / cColumn) / (xRow - xColumn);
					else if (descendingRow == 0)
						result(row, column) = scale * (static_cast<MML::Real>(2.0) * n * n + static_cast<MML::Real>(1.0)) / static_cast<MML::Real>(6.0);
					else if (descendingRow == n)
						result(row, column) = -scale * (static_cast<MML::Real>(2.0) * n * n + static_cast<MML::Real>(1.0)) / static_cast<MML::Real>(6.0);
					else
						result(row, column) = scale * (-xRow / (static_cast<MML::Real>(2.0) * (static_cast<MML::Real>(1.0) - xRow * xRow)));
				}
			}
			return result;
		}

		Matrix<Real> secondDerivativeMatrix() const
		{
			Matrix<Real> first = firstDerivativeMatrix();
			Matrix<Real> second(_dimension, _dimension);
			for (int row = 0; row < _dimension; ++row) {
				for (int column = 0; column < _dimension; ++column) {
					Real value = static_cast<MML::Real>(0.0);
					for (int inner = 0; inner < _dimension; ++inner)
						value += first(row, inner) * first(inner, column);
					second(row, column) = value;
				}
			}
			return second;
		}
	};
}

#endif // MML_CHEBYSHEV_COLLOCATION_SPACE_1D_H
