///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Algebra_base.h                                                      ///
///  Description: Aggregate header for foundational algebraic types                   ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see licenses/MML-Core-LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////

/// @file Algebra_base.h
/// @brief Aggregate header for algebraic types and algorithms.
/// This header includes finite groups, permutations, modular arithmetic,
/// finite fields, polynomial types, representations, Lie group primitives,
/// law checks, and algorithms over these structures.
///
/// Main types included here:
/// - AlgebraTraits and AlgebraEquality - common algebraic structure traits
/// - Permutation and PermutationParity - finite permutation operations
/// - FiniteGroup, CyclicGroup, DihedralGroup, and GroupAction
/// - ModInt and ModularRing - modular arithmetic over integer residue classes
/// - Polynomial - generic polynomial type over arbitrary coefficient domains
/// - FiniteFieldElement - finite field element representation
/// - Representation - finite-dimensional matrix representation of group elements
/// - SO2, SO3, SE2, and SE3 - Lie groups for rotations and rigid motions
/// - Group law checks, finite-group and group-action algorithms
/// - Modular, finite-field matrix, polynomial, and representation algorithms

#if !defined MML_EXT_ALGEBRA_H
#define MML_EXT_ALGEBRA_H

#include <mml_ext/base/Algebra/AlgebraTraits.h>
#include <mml_ext/base/Algebra/Permutation.h>
#include <mml_ext/base/Algebra/FiniteGroup.h>
#include <mml_ext/base/Algebra/CyclicGroup.h>
#include <mml_ext/base/Algebra/DihedralGroup.h>
#include <mml_ext/base/Algebra/GroupAction.h>
#include <mml_ext/base/Algebra/ModInt.h>
#include <mml_ext/base/Algebra/ModularStructures.h>
#include <mml_ext/base/Algebra/Polynomial.h>
#include <mml_ext/base/Algebra/FiniteField.h>
#include <mml_ext/base/Algebra/Representation.h>
#include <mml_ext/base/Algebra/LieGroups.h>

#include <mml_ext/base/Algebra/Algorithms/AlgebraLawChecks.h>
#include <mml_ext/base/Algebra/Algorithms/FiniteGroupAlgorithms.h>
#include <mml_ext/base/Algebra/Algorithms/GroupActionAlgorithms.h>
#include <mml_ext/base/Algebra/Algorithms/ModularArithmeticAlgorithms.h>
#include <mml/algorithms/MatrixAlg/FieldMatrixAlgorithms.h>
#include <mml_ext/base/Algebra/Algorithms/PolynomialAlgorithms.h>
#include <mml_ext/base/Algebra/Algorithms/RepresentationAlgorithms.h>

#endif // MML_EXT_ALGEBRA_H