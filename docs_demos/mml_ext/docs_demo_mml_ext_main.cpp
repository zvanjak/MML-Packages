void Docs_Demo_Geometry();
void Docs_Demo_ExactArithmetic();
void Docs_Demo_FieldLineTracer_MovingCharge();
void Docs_Demo_FunctionSpaces();
void Docs_Demo_Algebra();
void Docs_Demo_DiscreteAlgebraCookbook();
void Docs_Demo_Graph();
void Docs_Demo_GraphAlgorithms();
void Docs_Demo_GraphContracts();
void Docs_Demo_GraphCookbook();
void Docs_Demo_Ext_LinearProgramming();

#include <string_view>

int main(int argc, char** argv)
{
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
    if (argc == 2 && std::string_view(argv[1]) == "--function-spaces") {
        Docs_Demo_FunctionSpaces();
        return 0;
    }
    Docs_Demo_FieldLineTracer_MovingCharge();
}
