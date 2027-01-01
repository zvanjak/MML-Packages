#include <mml_ext/base/Algebra_base.h>
#include <array>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace MML;

namespace {
	using F2 = Algebra::PrimeFieldElement<2>;

	struct Cookbook_GF4_Modulus
	{
		static Algebra::Polynomial<F2> modulus()
		{
			return Algebra::Polynomial<F2>({ F2(1), F2(1), F2(1) });
		}
	};

	template<class Container>
	std::string Cookbook_FormatIntContainer(const Container& values)
	{
		std::ostringstream text;
		text << "[";
		for (std::size_t index = 0; index < values.size(); ++index) {
			if (index > 0) text << ",";
			text << values[index];
		}
		text << "]";
		return text.str();
	}

	template<int Modulus>
	std::string Cookbook_FormatModInt(Algebra::ModInt<Modulus> value)
	{
		return std::to_string(value.value());
	}

	template<class FieldElement>
	std::string Cookbook_FormatGFElement(const FieldElement& value)
	{
		std::ostringstream text;
		text << "[";
		const auto& coefficients = value.coefficients();
		for (std::size_t index = 0; index < coefficients.size(); ++index) {
			if (index > 0) text << ",";
			text << coefficients[index].value();
		}
		text << "]";
		return text.str();
	}

	std::vector<std::vector<int>> Cookbook_BinaryColorings(int count)
	{
		std::vector<std::vector<int>> colorings;
		const int total = 1 << count;
		colorings.reserve(static_cast<std::size_t>(total));
		for (int mask = 0; mask < total; ++mask) {
			std::vector<int> coloring(static_cast<std::size_t>(count));
			for (int position = 0; position < count; ++position)
				coloring[static_cast<std::size_t>(position)] = (mask >> position) & 1;
			colorings.push_back(std::move(coloring));
		}
		return colorings;
	}
	void Cookbook_Recipe26_1_DataPermutation(std::ostream& out)
	{
		std::array<std::string, 4> wiredChannels = { "pressure", "temperature", "humidity", "voltage" };
		Algebra::Permutation<4> wiringFix = Algebra::Permutation<4>::from_cycles({ {0, 2, 1} });
		auto correctedChannels = wiringFix.apply(wiredChannels);
		auto rawChannelsAgain = wiringFix.inverse().apply(correctedChannels);

		out << "  [26.1] corrected channel order = " << Cookbook_FormatIntContainer(wiringFix.images())
		    << ", corrected[0] = " << correctedChannels[0]
		    << ", inverse restores[0] = " << rawChannelsAgain[0]
		    << ", order = " << wiringFix.order()
		    << ", sign = " << wiringFix.sign() << "\n";
	}

	// 26.2 Model polygon symmetries with a dihedral group
	void Cookbook_Recipe26_2_DihedralSymmetry(std::ostream& out)
	{
		Algebra::DihedralGroup square(4);
		const auto rotation = square.rotation(1);
		const auto reflection = square.reflection();
		const auto relation = square.compose(square.compose(reflection, rotation), reflection);
		const auto rotationInverse = square.inverse(rotation);
		const auto reflectedVertices = square.permutation(reflection).images();
		const auto generated = Algebra::GeneratedSubgroup(square, { rotation, reflection });

		out << "  [26.2] D4 order = " << square.order()
		    << ", reflection maps vertices to " << Cookbook_FormatIntContainer(reflectedVertices)
		    << ", s*r*s = r^-1 -> " << std::boolalpha << (relation == rotationInverse)
		    << ", generated subgroup size = " << generated.size() << "\n";
	}

	// 26.3 Count distinct binary bracelets with Burnside's lemma
	void Cookbook_Recipe26_3_BurnsideBracelets(std::ostream& out)
	{
		Algebra::DihedralGroup braceletSymmetry(6);
		const auto colorings = Cookbook_BinaryColorings(6);
		auto action = Algebra::MakeGroupAction<Algebra::DihedralElement, std::vector<int>>(
			[&braceletSymmetry](const Algebra::DihedralElement& element, const std::vector<int>& coloring) {
				return braceletSymmetry.permutation(element).apply(coloring);
			});

		const std::size_t distinctBracelets = Algebra::BurnsideCount(braceletSymmetry, action, colorings);
		const std::size_t fixedByOneStepRotation = Algebra::FixedPointCount(
			braceletSymmetry, action, braceletSymmetry.rotation(1), colorings);
		const auto orbits = Algebra::OrbitPartition(braceletSymmetry, action, colorings);

		out << "  [26.3] binary bracelets with 6 beads: raw patterns = " << colorings.size()
		    << ", symmetry classes = " << distinctBracelets
		    << ", orbit partition size = " << orbits.size()
		    << ", fixed by one-step rotation = " << fixedByOneStepRotation << "\n";
	}

	// 26.4 Exact modular arithmetic and prime fields
	void Cookbook_Recipe26_4_ModularArithmetic(std::ostream& out)
	{
		using Z12 = Algebra::ModInt<12>;
		using F7 = Algebra::PrimeFieldElement<7>;
		Algebra::ModularRing<12> clockRing;
		Algebra::PrimeField<7> field7;

		Z12 clockValue = Z12(10) + Z12(5);
		bool sixHasInverse = true;
		try {
			(void)Z12(6).inverse();
		}
		catch (const DomainError&) {
			sixHasInverse = false;
		}

		F7 quotient = F7(3) / F7(2);
		F7 primitive = Algebra::PrimitiveRoot<7>();
		bool ringLaws = Algebra::CheckRingLaws(clockRing);
		bool fieldLaws = Algebra::CheckFieldLaws(field7);

		out << "  [26.4] 10+5 mod 12 = " << Cookbook_FormatModInt(clockValue)
		    << ", 6 inverse exists in Z12 = " << std::boolalpha << sixHasInverse
		    << ", 3/2 in F7 = " << Cookbook_FormatModInt(quotient)
		    << ", primitive root F7 = " << Cookbook_FormatModInt(primitive)
		    << ", ring/field laws = " << ringLaws << "/" << fieldLaws << "\n";
	}

	// 26.5 Solve an exact linear system over a finite field
	void Cookbook_Recipe26_5_FiniteFieldLinearSystem(std::ostream& out)
	{
		using F7 = Algebra::PrimeFieldElement<7>;
		MatrixNM<F7, 2, 2> system{{ F7(2), F7(3) }, { F7(4), F7(1) }};
		std::array<F7, 2> rightHandSide = { F7(1), F7(6) };

		const auto inverse = Algebra::FieldMatrixInverse(system);
		const F7 determinant = Algebra::FieldMatrixDeterminant(system);
		const std::array<F7, 2> solution = {
			inverse(0, 0) * rightHandSide[0] + inverse(0, 1) * rightHandSide[1],
			inverse(1, 0) * rightHandSide[0] + inverse(1, 1) * rightHandSide[1]
		};
		const F7 check0 = system(0, 0) * solution[0] + system(0, 1) * solution[1];
		const F7 check1 = system(1, 0) * solution[0] + system(1, 1) * solution[1];

		out << "  [26.5] exact F7 solve: det = " << Cookbook_FormatModInt(determinant)
		    << ", solution = [" << Cookbook_FormatModInt(solution[0]) << ","
		    << Cookbook_FormatModInt(solution[1]) << "]"
		    << ", A*x = [" << Cookbook_FormatModInt(check0) << ","
		    << Cookbook_FormatModInt(check1) << "]\n";
	}

	// 26.6 Build a tiny extension field from a polynomial modulus
	void Cookbook_Recipe26_6_ExtensionField(std::ostream& out)
	{
		using GF4 = Algebra::FiniteFieldElement<2, 2, Cookbook_GF4_Modulus>;
		const GF4 alpha{ F2(0), F2(1) };
		Algebra::ExtensionField<2, 2, Cookbook_GF4_Modulus> field;

		const GF4 alphaSquared = alpha * alpha;
		const GF4 alphaPlusOne = alpha + GF4(1);
		const GF4 inverse = alpha.inverse();
		const bool irreducible = Algebra::IsIrreducible(Cookbook_GF4_Modulus::modulus());
		const bool fieldLaws = Algebra::CheckFieldLaws(field);

		out << "  [26.6] GF(4): alpha^2 = " << Cookbook_FormatGFElement(alphaSquared)
		    << ", alpha+1 = " << Cookbook_FormatGFElement(alphaPlusOne)
		    << ", alpha^-1 = " << Cookbook_FormatGFElement(inverse)
		    << ", modulus irreducible = " << std::boolalpha << irreducible
		    << ", field laws = " << fieldLaws << "\n";
	}

	void Cookbook_Recipe26_Algebra(std::ostream& out)
	{
		Cookbook_Recipe26_1_DataPermutation(out);
		Cookbook_Recipe26_2_DihedralSymmetry(out);
		Cookbook_Recipe26_3_BurnsideBracelets(out);
		Cookbook_Recipe26_4_ModularArithmetic(out);
		Cookbook_Recipe26_5_FiniteFieldLinearSystem(out);
		Cookbook_Recipe26_6_ExtensionField(out);
	}
}

void Docs_Demo_DiscreteAlgebraCookbook() { Cookbook_Recipe26_Algebra(std::cout); }
