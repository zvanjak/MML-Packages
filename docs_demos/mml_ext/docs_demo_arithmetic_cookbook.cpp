///////////////////////////////////////////////////////////////////////////////////////////
// docs_demos_cookbook.cpp - runnable counterpart of docs/COOKBOOK.md
// Core cookbook recipes live here; optional recipes move with their extensions.
// Every retained recipe snippet in COOKBOOK.md
// must compile and execute here (docs<->demos contract, AGENTS.md).
///////////////////////////////////////////////////////////////////////////////////////////
#include <mml_ext/base/Combinatorics.h>
#include <mml_ext/base/NumberTheory.h>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace MML;
namespace {
	std::string GraphIndices(const std::vector<size_t>& indices)
	{
		std::ostringstream text;
		text << "[";
		for (size_t i = 0; i < indices.size(); ++i) {
			if (i > 0) text << ", ";
			text << indices[i];
		}
		text << "]";
		return text.str();
	}

	///////////////////////////////////////////////////////////////////////////
	// Recipe 30: Combinatorics and number theory
	///////////////////////////////////////////////////////////////////////////

	// 30.1 Select a committee, then assign distinct roles
	void Cookbook_Recipe30_1_CommitteesAndRoles(std::ostream& out)
	{
		const int people = 10;
		const int committeeSize = 4;
		long long committeeCount = Combinatorics::BinomialCoefficient(people, committeeSize);
		long long rolesPerCommittee = Combinatorics::FallingFactorial(committeeSize, 3);

		long long enumeratedCommittees = 0;
		long long enumeratedRoleAssignments = 0;
		std::vector<int> firstCommittee;
		Combinatorics::ForEachCombination(people, committeeSize, [&](const std::vector<int>& committee) {
			if (firstCommittee.empty()) firstCommittee = committee;
			++enumeratedCommittees;
			Combinatorics::ForEachPermutation(committeeSize, [&](const std::vector<int>&) {
				++enumeratedRoleAssignments;
			});
		});

		out << "  [30.1] committees = " << committeeCount << " (enumerated " << enumeratedCommittees
		    << "), 3-role assignments per committee = " << rolesPerCommittee
		    << ", total assignments = " << enumeratedRoleAssignments << "\n";
	}

	// 30.2 Enumerate constrained integer resource allocations
	void Cookbook_Recipe30_2_ResourcePartitions(std::ostream& out)
	{
		const int units = 12;
		long long allPartitions = Combinatorics::PartitionCount(units);
		long long feasible = 0;
		std::vector<int> firstFeasible;
		Combinatorics::ForEachPartition(units, [&](const std::vector<int>& allocation) {
			if (allocation.size() == 3 && allocation.front() <= 6 && allocation.back() >= 2) {
				if (firstFeasible.empty()) firstFeasible = allocation;
				++feasible;
			}
		});

		out << "  [30.2] partitions of 12 = " << allPartitions
		    << ", feasible 3-project allocations (2..6 each) = " << feasible
		    << ", first = " << GraphIndices(std::vector<size_t>(firstFeasible.begin(), firstFeasible.end())) << "\n";
	}

	// 30.3 Count groupings of labeled objects
	void Cookbook_Recipe30_3_LabeledGroups(std::ostream& out)
	{
		const int students = 8;
		long long exactlyThreeTeams = Combinatorics::StirlingSecond(students, 3);
		long long anyNumberOfTeams = Combinatorics::BellNumber(students);
		long long threeNamedTeams = exactlyThreeTeams * Combinatorics::FallingFactorial(3, 3);

		out << "  [30.3] group 8 students: exactly 3 unlabeled teams = " << exactlyThreeTeams
		    << ", 3 named teams = " << threeNamedTeams
		    << ", any number of nonempty teams = " << anyNumberOfTeams << "\n";
	}

	// 30.4 Analyze an integer through its prime structure
	void Cookbook_Recipe30_4_PrimeStructure(std::ostream& out)
	{
		const long long value = 360360;
		auto powers = NumberTheory::FactorizePowers(value);
		const std::uint64_t primeA = 1000000007ull;
		const std::uint64_t primeB = 1000000009ull;
		auto semiprimeFactors = NumberTheory::Factorize(primeA * primeB);

		out << "  [30.4] " << value << " factors:";
		for (const auto& [prime, exponent] : powers)
			out << " " << prime << "^" << exponent;
		out << "; divisors = " << NumberTheory::DivisorCount(value)
		    << ", divisor sum = " << NumberTheory::DivisorSum(value)
		    << ", phi = " << NumberTheory::EulerTotient(value)
		    << ", mu = " << NumberTheory::MobiusMu(value)
		    << "; large semiprime -> " << semiprimeFactors[0] << " * " << semiprimeFactors[1] << "\n";
	}

	// 30.5 Educational RSA-style encryption round trip
	void Cookbook_Recipe30_5_ToyRSA(std::ostream& out)
	{
		const std::uint64_t p = 61, q = 53;
		const std::uint64_t modulus = p * q;
		const long long phi = static_cast<long long>((p - 1) * (q - 1));
		const std::uint64_t publicExponent = 17;
		const std::uint64_t privateExponent = NumberTheory::ModInverse(publicExponent, phi);
		const std::uint64_t message = 65;
		const std::uint64_t encrypted = NumberTheory::ModPow(message, publicExponent, modulus);
		const std::uint64_t decrypted = NumberTheory::ModPow(encrypted, privateExponent, modulus);

		out << "  [30.5] toy RSA: n=" << modulus << ", phi=" << phi << ", e=" << publicExponent
		    << ", d=" << privateExponent << ", " << message << " -> " << encrypted
		    << " -> " << decrypted << " (educational only)\n";
	}

	// 30.6 Synchronize repeating schedules with CRT
	void Cookbook_Recipe30_6_ChineseRemainder(std::ostream& out)
	{
		auto coprime = NumberTheory::ChineseRemainder({ 2, 3, 2 }, { 3, 5, 7 });
		auto nonCoprime = NumberTheory::ChineseRemainder({ 1, 4 }, { 6, 9 });
		long long bezoutX, bezoutY;
		long long gcd = NumberTheory::ExtendedGcd(6, 9, bezoutX, bezoutY);
		bool inconsistentRejected = false;
		try {
			(void)NumberTheory::ChineseRemainder({ 0, 1 }, { 2, 4 });
		} catch (const DomainError&) {
			inconsistentRejected = true;
		}

		out << "  [30.6] CRT: first alignment = " << coprime.first << " mod " << coprime.second
		    << ", non-coprime alignment = " << nonCoprime.first << " mod " << nonCoprime.second
		    << ", gcd(6,9) = " << gcd << " = 6*(" << bezoutX << ") + 9*(" << bezoutY
		    << "), inconsistent rejected = " << std::boolalpha << inconsistentRejected << "\n";
	}

	void Cookbook_Recipe30_CombinatoricsAndNumberTheory(std::ostream& out)
	{
		Cookbook_Recipe30_1_CommitteesAndRoles(out);
		Cookbook_Recipe30_2_ResourcePartitions(out);
		Cookbook_Recipe30_3_LabeledGroups(out);
		Cookbook_Recipe30_4_PrimeStructure(out);
		Cookbook_Recipe30_5_ToyRSA(out);
		Cookbook_Recipe30_6_ChineseRemainder(out);
	}

}

void Docs_Demo_ExactArithmetic()
{
	Cookbook_Recipe30_CombinatoricsAndNumberTheory(std::cout);
}
