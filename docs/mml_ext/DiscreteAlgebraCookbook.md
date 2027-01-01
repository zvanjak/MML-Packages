# Discrete Algebra Cookbook

This recipe is supplied by the `MML_Ext` target, not plain core MML.
Run `MML_DocsApp --discrete-algebra` or `MML_Ext_DocsApp --discrete-algebra`.

## Recipe 26: Algebra: finite structures, symmetry, and exact arithmetic

MML's algebra layer lives in `<mml_ext/base/Algebra_base.h>`. It covers finite permutations,
finite groups and group actions, modular rings, prime fields, exact polynomial arithmetic,
finite-field matrices, and small extension fields.

These examples deliberately focus on finite and exact algebra. Continuous rotation and rigid-motion
groups also live under Algebra, but rotations are introduced in [Recipe 17](#recipe-17-quaternions)
and fit more naturally with geometry and coordinate-transformation recipes.

### 26.1 Reorder real data with permutations

**Problem:** four hardware channels are wired in the wrong order. Use a permutation to move the
labels into their corrected positions, then use the inverse to map back to the raw layout.

**Setup**

```cpp
#include <mml_ext/base/Algebra_base.h>

std::array<std::string, 4> wiredChannels = {
  "pressure", "temperature", "humidity", "voltage"
};
Algebra::Permutation<4> wiringFix = Algebra::Permutation<4>::from_cycles({ {0, 2, 1} });
```

**Solve**

```cpp
auto correctedChannels = wiringFix.apply(wiredChannels);
auto rawChannelsAgain = wiringFix.inverse().apply(correctedChannels);

auto images = wiringFix.images();
std::size_t order = wiringFix.order();
int sign = wiringFix.sign();
```

`images[i]` is the destination of index `i`. Applying the inverse recovers the original channel
layout. `order()` tells how many repeated applications return to the identity.

### 26.2 Model polygon symmetries with a dihedral group

**Problem:** a square marker can be rotated and mirrored. Work with the full symmetry group instead
of hand-writing separate rotation/reflection cases.

**Setup**

```cpp
Algebra::DihedralGroup square(4);
auto rotation = square.rotation(1);
auto reflection = square.reflection();
```

**Solve**

```cpp
auto relation = square.compose(square.compose(reflection, rotation), reflection);
auto rotationInverse = square.inverse(rotation);
auto reflectedVertices = square.permutation(reflection).images();
auto generated = Algebra::GeneratedSubgroup(square, { rotation, reflection });
```

The relation `s*r*s == r^-1` is the defining interaction between reflection and rotation in a
dihedral group. `permutation(element)` shows the action on polygon vertices, while
`GeneratedSubgroup` confirms that one rotation and one reflection generate all of `D4`.

### 26.3 Count distinct bracelets with Burnside's lemma

**Problem:** count visually distinct binary bracelets with six beads. There are $2^6=64$ raw
colorings, but many are the same after rotation or reflection.

**Setup**

```cpp
Algebra::DihedralGroup braceletSymmetry(6);
std::vector<std::vector<int>> colorings;
for (int mask = 0; mask < 64; ++mask) {
  std::vector<int> coloring(6);
  for (int position = 0; position < 6; ++position)
    coloring[position] = (mask >> position) & 1;
  colorings.push_back(coloring);
}

auto action = Algebra::MakeGroupAction<Algebra::DihedralElement, std::vector<int>>(
  [&braceletSymmetry](const Algebra::DihedralElement& element,
            const std::vector<int>& coloring) {
    return braceletSymmetry.permutation(element).apply(coloring);
  });
```

**Solve**

```cpp
std::size_t distinctBracelets = Algebra::BurnsideCount(braceletSymmetry, action, colorings);
std::size_t fixedByOneStepRotation = Algebra::FixedPointCount(
  braceletSymmetry, action, braceletSymmetry.rotation(1), colorings);
auto orbits = Algebra::OrbitPartition(braceletSymmetry, action, colorings);
```

Burnside's lemma computes

$$
|X/G|=\frac{1}{|G|}\sum_{g\in G}|\operatorname{Fix}(g)|.
$$

`BurnsideCount` also verifies that every transformed coloring remains in the supplied finite set,
which catches incomplete object lists.

### 26.4 Work exactly with modular arithmetic and prime fields

**Problem:** compare clock arithmetic with arithmetic in a prime field. Both are modular, but only
the prime field guarantees inverses for every nonzero element.

**Setup**

```cpp
using Z12 = Algebra::ModInt<12>;
using F7 = Algebra::PrimeFieldElement<7>;
Algebra::ModularRing<12> clockRing;
Algebra::PrimeField<7> field7;
```

**Solve**

```cpp
Z12 clockValue = Z12(10) + Z12(5);   // 3 mod 12
F7 quotient = F7(3) / F7(2);         // exact division in F7
F7 primitive = Algebra::PrimitiveRoot<7>();

bool ringLaws = Algebra::CheckRingLaws(clockRing);
bool fieldLaws = Algebra::CheckFieldLaws(field7);
```

`Z12(6).inverse()` throws because 6 is not a unit modulo 12. In `F7`, every nonzero element is a
unit, so division is exact finite-field arithmetic rather than floating-point arithmetic.

### 26.5 Solve an exact linear system over a finite field

**Problem:** solve a tiny modular constraint system over $F_7$ exactly, with no rounding or
conditioning questions.

**Setup**

```cpp
using F7 = Algebra::PrimeFieldElement<7>;
MatrixNM<F7, 2, 2> system{{ F7(2), F7(3) }, { F7(4), F7(1) }};
std::array<F7, 2> rightHandSide = { F7(1), F7(6) };
```

**Solve**

```cpp
auto inverse = Algebra::FieldMatrixInverse(system);
F7 determinant = Algebra::FieldMatrixDeterminant(system);

std::array<F7, 2> solution = {
  inverse(0, 0) * rightHandSide[0] + inverse(0, 1) * rightHandSide[1],
  inverse(1, 0) * rightHandSide[0] + inverse(1, 1) * rightHandSide[1]
};
```

`FieldMatrixInverse` performs Gaussian elimination over the field type itself. This is the right
tool for exact finite-field systems; do not use floating-point matrix inversion for this job.

### 26.6 Build a tiny extension field from polynomials

**Problem:** construct $GF(4)$ as $F_2[x]/(x^2+x+1)$ and verify the defining relation for
`alpha = x`.

**Setup**

```cpp
using F2 = Algebra::PrimeFieldElement<2>;

struct GF4Modulus {
  static Algebra::Polynomial<F2> modulus()
  {
    return Algebra::Polynomial<F2>({ F2(1), F2(1), F2(1) });
  }
};

using GF4 = Algebra::FiniteFieldElement<2, 2, GF4Modulus>;
GF4 alpha{ F2(0), F2(1) };
Algebra::ExtensionField<2, 2, GF4Modulus> field;
```

**Solve**

```cpp
GF4 alphaSquared = alpha * alpha;
GF4 alphaPlusOne = alpha + GF4(1);
GF4 inverse = alpha.inverse();

bool irreducible = Algebra::IsIrreducible(GF4Modulus::modulus());
bool fieldLaws = Algebra::CheckFieldLaws(field);
```

The modulus $x^2+x+1$ implies $x^2=x+1$ in characteristic 2, so `alpha * alpha` equals
`alpha + 1`. This is the same construction pattern used for larger finite fields, just small
enough to inspect directly.

**Notes**

- Permutations use zero-based images: `images[i]` is the destination of index `i`.
- `compose(left,right)` means `left * right`; for transformations, `right` is applied first.
- Finite law checks enumerate all elements, so they are meant for small structures and examples.
- `ModInt<n>` is a modular ring element; `PrimeFieldElement<p>` is the field-safe alias when `p`
  is prime.
- Extension-field modulus polynomials must be monic, irreducible, and have the declared degree.
- Runnable version: `Cookbook_Recipe26_Algebra()` in
  [docs_demo_discrete_algebra_cookbook.cpp](../../docs_demos/mml_ext/docs_demo_discrete_algebra_cookbook.cpp).
