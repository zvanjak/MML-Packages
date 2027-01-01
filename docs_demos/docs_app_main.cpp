void Docs_Demo_Geometry();
void Docs_Demo_ExactArithmetic();
// Optimization
void Docs_Demo_GeneticAlgorithm();
void Docs_Demo_IterativeLifecycle();
void Docs_Demo_LinearProgramming();
void Docs_Demo_Ext_LinearProgramming();
void Docs_Demo_NSGA2();
void Docs_Demo_SimulatedAnnealing();

// PDE
void Docs_Demo_PDE_1D_Heat();
void Docs_Demo_PDE_1D_Poisson();
void Docs_Demo_PDE_2D_Laplace();
void Docs_Demo_PDE_Elliptic_Verification();
void Docs_Demo_PDE_Gallery();
void Docs_Demo_PDE_Parabolic_Verification();
void Docs_Demo_PDE_RoomTemperature();

// MML_Ext
void Docs_Demo_FieldLineTracer_MovingCharge();
void Docs_Demo_FunctionSpaces();
void Docs_Demo_Algebra();
void Docs_Demo_DiscreteAlgebraCookbook();
void Docs_Demo_Graph();
void Docs_Demo_GraphAlgorithms();
void Docs_Demo_GraphContracts();
void Docs_Demo_GraphCookbook();

// Symbolic
void Docs_Demo_Symbolic_Engine();
void Docs_Demo_SharedExceptions();
void Docs_Demo_SpectrumLayering();
void Docs_Demo_ScalarNamespace();

#include <string_view>

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--exact-arithmetic") {
        Docs_Demo_ExactArithmetic();
        return 0;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--geometry") {
        Docs_Demo_Geometry();
        return 0;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--linear-programming") {
        Docs_Demo_Ext_LinearProgramming();
        return 0;
    }
	if (argc == 2 && std::string_view(argv[1]) == "--graphs") {
		Docs_Demo_Graph();
		Docs_Demo_GraphAlgorithms();
		Docs_Demo_GraphContracts();
		Docs_Demo_GraphCookbook();
		return 0;
	}
	if (argc == 2 && std::string_view(argv[1]) == "--graph-contracts") {
		Docs_Demo_GraphContracts();
		return 0;
	}
	if (argc == 2 && std::string_view(argv[1]) == "--discrete-algebra") {
		Docs_Demo_Algebra();
		Docs_Demo_DiscreteAlgebraCookbook();
		return 0;
	}
	if (argc == 2 && std::string_view(argv[1]) == "--scalar-namespace") {
		Docs_Demo_ScalarNamespace();
		return 0;
	}
	if (argc == 2 && std::string_view(argv[1]) == "--spectrum-layering") {
		Docs_Demo_SpectrumLayering();
		return 0;
	}
	if (argc == 2 && std::string_view(argv[1]) == "--exception-ownership") {
		Docs_Demo_SharedExceptions();
		return 0;
	}
	if (argc == 2 && std::string_view(argv[1]) == "--function-spaces") {
		Docs_Demo_FunctionSpaces();
		return 0;
	}
	// Optimization
	Docs_Demo_IterativeLifecycle();
	Docs_Demo_GeneticAlgorithm();
	// Docs_Demo_LinearProgramming();
	// Docs_Demo_NSGA2();
	// Docs_Demo_SimulatedAnnealing();

	// PDE
	// Docs_Demo_PDE_1D_Heat();
	// Docs_Demo_PDE_1D_Poisson();
	// Docs_Demo_PDE_2D_Laplace();
	// Docs_Demo_PDE_Elliptic_Verification();
	// Docs_Demo_PDE_Gallery();
	// Docs_Demo_PDE_Parabolic_Verification();
	// Docs_Demo_PDE_RoomTemperature();

	// MML_Ext
	// Docs_Demo_FieldLineTracer_MovingCharge();

	// Symbolic
	Docs_Demo_Symbolic_Engine();
}
