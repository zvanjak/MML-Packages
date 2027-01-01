///////////////////////////////////////////////////////////////////////////////////////////
// docs_demos_cookbook.cpp - runnable counterpart of docs/COOKBOOK.md
// Core cookbook recipes live here; optional recipes move with their extensions.
// Every retained recipe snippet in COOKBOOK.md
// must compile and execute here (docs<->demos contract, AGENTS.md).
///////////////////////////////////////////////////////////////////////////////////////////
#include "test_data/parametric_surfaces_defs.h"
#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/MMLBase.h>
#include <mml/base/Function.h>
#include <mml/base/ComplexFunction.h>
#include <mml/base/ChebyshevApproximation.h>
#include <mml_ext/base/Combinatorics.h>
#include <mml/base/InterpolatedFunction.h>
#include <mml/base/Polynom.h>
#include <mml/base/Geometry/Geometry3D.h>
#include <mml/base/Geometry/Geometry3DBodies.h>
#include <mml_ext/base/NumberTheory.h>
#include <mml/base/Quaternions.h>
#include <mml/base/ODESystem.h>
#include <mml/interfaces/IODESystemWithEvents.h>
#include <mml/core/LinAlgEqSolvers/LinAlgDirect.h>
#include <mml/core/ComplexAnalysis.h>
#include <mml/core/Derivation.h>
#include <mml/core/Curves.h>
#include <mml/core/Surfaces.h>
#include <mml/core/CoordTransf/CoordTransfBase.h>
#include <mml/core/CoordTransf/CoordTransfSpherical.h>
#include <mml/core/CoordTransf/CoordTransfCylindrical.h>
#include <mml/core/Fields/Fields.h>
#include <mml/core/Fields/ScalarFieldOperations.h>
#include <mml/core/Fields/VectorFieldOperations.h>
#include <mml/core/MetricTensor.h>
#include <mml/base/Tensor/Tensor2.h>
#include <mml/base/Tensor/Tensor4.h>
#include <mml_ext/core/DifferentialGeometry/Frames.h>
#include <mml/core/Integration.h>
#include <mml/core/Integration/MonteCarloIntegration.h>
#include <mml/core/Integration/PathIntegration.h>
#include <mml/core/Integration/SurfaceIntegration.h>
#include <mml/systems/LinearSystem.h>
#include <mml/algorithms/EigenSystemSolvers.h>
#include <mml/algorithms/MatrixAlg.h>
#include <mml/algorithms/Analyzers/MatrixAnalyzer.h>
#include <mml/algorithms/Analyzers/FunctionsAnalyzer.h>
#include <mml/algorithms/Fourier/Fourier.h>
#include <mml/algorithms/Fourier/FourierConvolution.h>
#include <mml/algorithms/Fourier/FourierRealFFT.h>
#include <mml/algorithms/Fourier/FourierSpectrum.h>
#include <mml/algorithms/Fourier/FourierWindowing.h>
#include <mml/algorithms/ComputationalGeometry.h>
#include <mml/algorithms/CompGeometry/KDTree.h>
#include <mml/algorithms/Statistics.h>
#include <mml/algorithms/Statistics/Distributions.h>
#include <mml/algorithms/Statistics/Histogram.h>
#include <mml/algorithms/RootFinding.h>
#include <mml/algorithms/RootFinding/RootFindingPolynoms.h>
#include <mml/algorithms/RootFinding/RootFindingComplex.h>
#include <mml/algorithms/DAESolvers.h>
#include <mml/algorithms/ODESolvers.h>
#include <mml/algorithms/ODESolvers/ODESolverEventDetection.h>
#include <mml/algorithms/CurveFitting.h>
#include <mml/algorithms/Optimization/Optimization.h>
#include <mml/algorithms/Optimization/OptimizationMultidim.h>
#include <mml_ext/algorithms/Geodesic.h>
#include <mml/tools/DataLoader.h>
#endif

#include <array>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>


using namespace MML;
namespace {

	void Cookbook_Recipe15_4_FrenetFrame(std::ostream& out)
	{
		Curves::HelixCurve helix(1.5, 0.4);
		Real t = 1.0;
		Vector3Cartesian tangent, normal, binormal;
		helix.getMovingTrihedron(t, tangent, normal, binormal);
		auto frame = DifferentialGeometry::ComputeFrenetFrame<3>(helix, t);

		out << "  [15.4] Frenet frame at t=1: T=" << tangent
		    << ", N=" << normal
		    << ", B=" << binormal
		    << ", speed=" << frame.speed
		    << ", curvature=" << frame.curvature << "\n";
	}

	void Cookbook_Recipe22_1_InducedMetric(std::ostream& out)
	{
		Surfaces::Sphere sphere(2.0);                   // R = 2, parametrized by (theta, phi)
		DifferentialGeometry::InducedMetric2D g(sphere);

		VectorN<Real, 2> pos{ Constants::PI / 3, 0.5 }; // theta = 60 deg
		Tensor2<2> g_ij = g(pos);

		Real K = DifferentialGeometry::GaussianCurvatureIntrinsic(g, pos);

		out << "  [22.1] induced metric: g_tt = " << g_ij(0, 0) << " (R^2 = 4), g_pp = "
		    << g_ij(1, 1) << " (R^2 sin^2 t = 3)\n"
		    << "  [22.1] Gaussian curvature K = " << K << " (exact 1/R^2 = 0.25)\n";
	}

	void Cookbook_Recipe22_2_Geodesics(std::ostream& out)
	{
		Surfaces::Sphere sphere(1.0);
		DifferentialGeometry::InducedMetric2D metric(sphere);

		// start on the equator heading north-east at unit speed
		VectorN<Real, 2> pos0{ Constants::PI / 2, 0.0 };
		VectorN<Real, 2> vel0{ -1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0) };

		auto sol = IntegrateGeodesicFixedStep<2>(metric, pos0, vel0, 0.0, 2 * Constants::PI, 2000);

		auto end = sol.getXValuesAtEnd();               // (theta, phi, vtheta, vphi)
		Real speedSq = end[2] * end[2] + std::sin(end[0]) * std::sin(end[0]) * end[3] * end[3];

		out << "  [22.2] after one circumference (lambda = 2 pi): theta = " << end[0]
		    << " (start pi/2 = " << Constants::PI / 2 << "), phi = " << end[1]
		    << " (start + 2 pi = " << 2 * Constants::PI << ")\n"
		    << "  [22.2] |v|^2 conserved: " << speedSq << " (exact 1)\n";
	}

	void Cookbook_Recipe22_3_Holonomy(std::ostream& out)
	{
		Surfaces::Sphere sphere(1.0);
		DifferentialGeometry::InducedMetric2D metric(sphere);

		const Real theta0 = Constants::PI / 3;          // 60 deg colatitude circle
		ParametricCurveFromStdFunc<2> latitude(std::function<VectorN<Real, 2>(Real)>(
			[theta0](Real t) { return VectorN<Real, 2>{ theta0, t }; }));

		VectorN<Real, 2> V0{ 1.0, 0.0 };                // unit vector pointing south
		auto sol = IntegrateParallelTransportFixedStep<2>(metric, latitude, V0, 0.0, 2 * Constants::PI, 2000);

		auto Vend = sol.getXValuesAtEnd();

		// angle between start and transported vector, measured BY THE METRIC
		VectorN<Real, 2> pos{ theta0, 0.0 };
		Tensor2<2> g_ij = metric(pos);
		Real dot = 0.0, n0 = 0.0, n1 = 0.0;
		for (int i = 0; i < 2; i++)
			for (int j = 0; j < 2; j++) {
				dot += g_ij(i, j) * V0[i] * Vend[j];
				n0  += g_ij(i, j) * V0[i] * V0[j];
				n1  += g_ij(i, j) * Vend[i] * Vend[j];
			}
		Real angle = std::acos(dot / std::sqrt(n0 * n1));

		out << "  [22.3] transported around the 60 deg circle: V = (" << Vend[0] << ", " << Vend[1]
		    << "), started as (1, 0)\n"
		    << "  [22.3] holonomy angle = " << angle << " (Gauss-Bonnet: K x cap area = 2 pi (1 - cos 60) = pi = "
		    << Constants::PI << ")\n";
	}

	void Cookbook_Recipe22_DifferentialGeometry(std::ostream& out)
	{
		Cookbook_Recipe22_1_InducedMetric(out);
		Cookbook_Recipe22_2_Geodesics(out);
		Cookbook_Recipe22_3_Holonomy(out);
	}
}
void Docs_Demo_GeometryCookbook() { Cookbook_Recipe15_4_FrenetFrame(std::cout); Cookbook_Recipe22_DifferentialGeometry(std::cout); }
