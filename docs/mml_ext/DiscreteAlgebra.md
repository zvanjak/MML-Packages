# Discrete Algebra Extension

This header-only subsystem is part of the `mml_ext` extension in MML-Packages.
Link `MML_Ext` and include `<mml_ext/base/Algebra_base.h>` or individual headers in
`mml_ext/base/Algebra/`. Types stay in `MML::Algebra`; moved component guards and
arithmetic are unchanged. The new aggregate has an extension-specific guard so it
does not conflict with the relocated Lie-group aggregate `mml_ext/base/LieGroups_base.h`.

Run `MML_DocsApp --discrete-algebra` or `MML_Ext_DocsApp --discrete-algebra` for
[the worked demo](../../docs_demos/mml_ext/docs_demo_algebra.cpp) and
[all six runnable cookbook recipes](../../docs_demos/mml_ext/docs_demo_discrete_algebra_cookbook.cpp).

| Layer | Responsibility |
|-------|----------------|
| `mml_ext/base/Algebra/` | Finite/discrete value types, protocols and metadata |
| `mml_ext/base/Algebra/Algorithms/` | Exhaustive law checks and finite/discrete operations |
| `mml/algorithms/MatrixAlg/FieldMatrixAlgorithms.h` | Shared core generic field-matrix routines |
| `mml_ext/base/Algebra/LieGroups/` | Rotations and rigid motions |

## Structure Protocols

The C++17 API uses value types and free functions rather than an inheritance hierarchy.
The first supported protocols are:

```cpp
// Group
elements();
identity();
compose(left, right);
inverse(element);

// Ring
elements();
zero();
one();
add(left, right);
negate(element);
multiply(left, right);

// Field: ring protocol plus
inverse(nonzeroElement);
```

`compose(left, right)` returns the product `left * right`. When elements represent
transformations, `right` is applied first and `left` second. This matches matrix and
function composition.

`AlgebraTraits<Structure>` exposes `element_type`, `scalar_type`, static order,
dimension, and equality metadata. Structures may specialize it when the conservative
defaults are insufficient.

## Equality Policy

Exact finite algebra uses exact equality by default. Numerical structures must supply an
explicit equality predicate to law-checking functions. This prevents an implicit global
tolerance from changing the meaning of an algebraic law.

```cpp
auto approximatelyEqual = [tolerance](const Element& left, const Element& right) {
    return left.IsEqualTo(right, tolerance);
};

bool valid = Algebra::CheckGroupLaws(group, approximatelyEqual);
```

## Law Checks

Include `mml_ext/base/Algebra_base.h` for:

- `CheckClosure`
- `CheckAssociativity`
- `CheckIdentity`
- `CheckInverses`
- `CheckGroupLaws`
- `CheckRingLaws`
- `CheckFieldLaws`

The checks exhaustively enumerate finite structures and have cubic complexity in the
number of elements. They are intended for small structures, examples, and tests. Large
groups will require sampled or structure-specific algorithms in a higher layer.

Tests use tiny hand-defined structures with known laws and deliberate failures. This
keeps the foundation independent from later concrete implementations such as cyclic
groups and modular integers.

## Permutations And Finite Groups

Include `mml_ext/base/Algebra_base.h` for the foundational permutation types:

```cpp
using namespace MML::Algebra;

Permutation<4> rotation = Permutation<4>::from_cycles({{0, 1, 2, 3}});
DynamicPermutation runtimeRotation =
    DynamicPermutation::from_cycles(4, {{0, 1, 2, 3}});
```

Both types use zero-based images, where `images[i]` is the destination `p(i)`.
Composition follows the library-wide convention:

```text
compose(left, right)(i) = left(right(i))
```

Applying a permutation to a value container moves the value at source position `i` to
destination position `p(i)`. Thus the cycle `(0 1 2 3)` maps `[A,B,C,D]` to
`[D,A,B,C]`.

Available operations include identity, composition, inverse, cycle construction and
decomposition, parity/sign, minimal transposition count, permutation order, index
application, and safe application to equal-sized containers. Constructors reject
duplicate and out-of-range images.

`FiniteGroup<Element>` stores a finite element set, identity, composition, and inverse
operations. It validates basic representation invariants such as a present identity and
unique elements, while algebraic-law validation remains in Core:

```cpp
FiniteGroup<int> c3(
    {0, 1, 2}, 0,
    [](const int& a, const int& b) { return (a + b) % 3; },
    [](const int& a) { return (3 - a) % 3; });

bool valid = CheckGroupLaws(c3);
```

## Cyclic And Dihedral Groups

`CyclicGroup(n)` represents $C_n$ with canonical elements `r^k`. Exponents are
normalized modulo $n$, including negative exponents:

```cpp
CyclicGroup c5(5);
auto r = c5.generator();
auto r4 = c5.rotation(-1);
auto identity = c5.compose(r, c5.inverse(r));
```

`DihedralGroup(n)` represents the order-$2n$ symmetry group $D_n$ of a regular
$n$-gon. Elements use the canonical form $r^k s^f$, stored as `rotation` and
`reflected`. The API exposes rotations, indexed reflections, and the distinguished
reflection $s$:

```cpp
DihedralGroup d4(4);
auto r = d4.generator();
auto s = d4.reflection();
auto relation = d4.compose(d4.compose(s, r), s); // r^-1
```

Both groups expose their natural action on polygon vertex indices as a
`DynamicPermutation`. Rotation `r^k` maps vertex $i$ to $i+k$. The distinguished
dihedral reflection maps $i$ to $-i$, with all indices reduced modulo $n$.

Core finite-group algorithms work with any structure following the group protocol:

- `element_order(group, element)`
- `CayleyTable(group)`, returning stable indices into `group.elements()`
- `GeneratedSubgroup(group, generators)`
- `ConjugacyClasses(group)`
- `MakeCayleyGraphData(group, generators)`

Cayley graph data contains an element list plus directed edges identified by source
index, destination index, and generator index. It deliberately contains no rendering
or file-format dependency, so Tools and external visualizers can serialize it later.

## Group Actions And Burnside Counting

`GroupAction<GroupElement, Object>` is the Base value adapter for a left action. Its
convention is `apply(g, x) = g.x`, with the laws

$$
e.x=x, \qquad (gh).x=g.(h.x).
$$

Use `MakeGroupAction` to wrap a lambda without introducing an inheritance hierarchy:

```cpp
DihedralGroup d5(5);
auto vertices = MakeGroupAction<DihedralElement, int>(
    [&d5](const DihedralElement& g, const int& vertex) {
        return d5.permutation(g).apply(vertex);
    });

auto orbit = Orbit(d5, vertices, 0);
auto stabilizer = Stabilizer(d5, vertices, 0);
```

Core provides:

- `Orbit` and `OrbitPartition`
- `Stabilizer`
- `IsInvariant` for an object under every group element
- `IsPredicateInvariant` for predicates preserved across a finite object set
- `FixedPoints` and `FixedPointCount`
- `BurnsideCount`

For a finite $G$-set $X$, Burnside's lemma computes

$$
|X/G|=\frac{1}{|G|}\sum_{g\in G}|\operatorname{Fix}(g)|.
$$

`BurnsideCount` verifies that every transformed object remains in the supplied finite
set and that the fixed-point average is integral. This catches incomplete coloring or
motif sets instead of returning a silently truncated count. Object equality is an
explicit policy parameter, allowing exact discrete actions and tolerance-aware
numerical actions to use the same algorithms.

## Modular Arithmetic And Prime Fields

`ModInt<Modulus>` is the exact scalar type for the residue ring
$\mathbb{Z}/n\mathbb{Z}$. Construction normalizes signed integers into the canonical
range $[0,n)$, and addition, subtraction, and multiplication use widened intermediate
arithmetic:

```cpp
using Z12 = ModInt<12>;
Z12 value = Z12(10) + Z12(5); // 3
```

Division is defined only by units. Calling `inverse()` or division on a non-unit throws
`DomainError`; inversion of zero throws `DivisionByZeroError`. This preserves the
difference between a general modular ring and a field with no zero divisors.

`IsPrime<P>` provides compile-time primality for small integer moduli.
`PrimeFieldElement<P>` rejects composite $P$ at compile time and aliases the exact
`ModInt<P>` scalar:

```cpp
static_assert(IsPrime<7>::value);
using F7 = PrimeFieldElement<7>;
F7 quotient = F7(3) / F7(2); // 5
```

`ModularRing<n>` and `PrimeField<p>` expose finite `elements`, `zero`, `one`, and
arithmetic operations for `CheckRingLaws` and `CheckFieldLaws`.

Core number-theory helpers include `PrimitiveRoot<p>`, `LegendreSymbol<p>`, and
`IsQuadraticResidue<p>`. `FieldMatrixDeterminant` and `FieldMatrixInverse` perform exact
Gaussian elimination over fixed-size `MatrixNM` field matrices. They intentionally do
not use `MatrixNM::GetInverse()`, whose pivot policy is designed for floating-point
matrices and numerical tolerances.

## Exact Polynomials And Extension Fields

`Algebra::Polynomial<Coeff>` is deliberately separate from MML's numerical `Polynom`.
It stores canonical exact coefficients in ascending-power order and removes trailing
zero coefficients. Its scope is finite algebra: addition, subtraction, multiplication,
evaluation, monic normalization, and division with remainder over coefficient fields.

Core provides `PolynomialGcd`, `PolynomialExtendedGcd`, `PolynomialPowMod`, and
`IsIrreducible`. The extended GCD result satisfies the exact Bézout identity

$$
s(x)a(x)+t(x)b(x)=\gcd(a,b).
$$

`FiniteFieldElement<P,N,ModulusPolynomial>` represents
$GF(P)[x]/(f(x))$ in the polynomial basis $1,x,\ldots,x^{N-1}$. The provider must expose
a `static modulus()` returning a documented monic, irreducible degree-$N$ polynomial:

```cpp
using F2 = PrimeFieldElement<2>;

struct GF4Modulus {
    static Polynomial<F2> modulus() { return {1, 1, 1}; } // x^2+x+1
};

using GF4 = FiniteFieldElement<2, 2, GF4Modulus>;
GF4 alpha{0, 1};
GF4 relation = alpha * alpha; // alpha + 1
```

The value type validates degree and monicity when the provider is first used. Use
`IsIrreducible` in tests or setup validation to verify user-supplied modulus
polynomials. Addition is coefficient-wise, multiplication is reduced modulo $f$, and
nonzero inversion uses $a^{-1}=a^{P^N-2}$.

`ExtensionField<P,N,Provider>` enumerates small fields in base-$P$ coefficient order
and exposes the finite-field protocol used by `CheckFieldLaws`. It is intended for
small educational and validation fields, not for enumerating cryptographic-size fields.

## Representations And Invariant Projection

`Representation<GroupElement,Scalar,N>` is the Base value adapter for a matrix-valued
map $\rho:G\to GL(N,Scalar)$. It stores an evaluator, exposes `matrix(g)`, and applies
the represented group element to `VectorN<Scalar,N>`:

```cpp
auto rho = MakeRepresentation<CyclicElement, Real, 2>(
    [](const CyclicElement& element) {
        // Return the matrix for r^element.exponent.
        return MatrixNM<Real, 2, 2>::Identity();
    });
```

Core provides:

- `VerifyRepresentation`, checking $\rho(gh)=\rho(g)\rho(h)$ and $\rho(e)=I$
- `Character`, returning $\chi(g)=\operatorname{tr}(\rho(g))$
- `IsCharacterConstantOnConjugacyClasses`
- `InvariantProjection`
- `SymmetrizeVector`
- generic `GroupAverage` for other additive and scalable objects

For finite groups over a scalar field whose characteristic does not divide $|G|$,
the invariant projection is

$$
P=\frac{1}{|G|}\sum_{g\in G}\rho(g).
$$

It satisfies $P^2=P$, and every vector in its image is fixed by the represented group.
Numerical representations should pass explicit matrix and scalar equality predicates to
homomorphism and character checks. Exact representations can use the default exact
comparisons. `GroupAverage` accepts explicit addition and scaling operations, allowing
the same mechanism to symmetrize vectors, tensors, and sampled functions without moving
those domain types into the Algebra layer.


## Core Geometry Is Separate

SO2/SO3/SE2/SE3 remain in MML core. The exact generic field-matrix routines are also core algorithms, included via `mml/algorithms/MatrixAlg/FieldMatrixAlgorithms.h`; this extension reuses them.
