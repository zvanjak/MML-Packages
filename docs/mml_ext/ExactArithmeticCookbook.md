## Recipe 30: Combinatorics and number theory

Exact counting and enumeration live in `<mml_ext/base/Combinatorics.h>`; runtime 64-bit integer
number theory lives in `<mml_ext/base/NumberTheory.h>`. Exact combinatorial values use `long long`
and throw `DomainError` on overflow. Counting may be fast even when enumerating every object is not.

### 30.1 Select a committee and assign roles

**Problem:** choose a four-person committee from ten people, then assign three distinct roles
(chair, secretary, treasurer) among its members.

```cpp
#include <mml_ext/base/Combinatorics.h>

const int people = 10;
const int committeeSize = 4;
long long committees = Combinatorics::BinomialCoefficient(people, committeeSize); // 210
long long rolesPerCommittee = Combinatorics::FallingFactorial(committeeSize, 3);   // 24
long long totalAssignments = committees * rolesPerCommittee;                      // 5040
```

Enumeration uses zero-based person indices and callback visitors:

```cpp
long long enumerated = 0;
Combinatorics::ForEachCombination(people, committeeSize, [&](const std::vector<int>& committee) {
    Combinatorics::ForEachPermutation(committeeSize, [&](const std::vector<int>& roleOrder) {
        ++enumerated; // roleOrder[0..2] select committee positions for the three roles
    });
});
// enumerated = 5040
```

Use counting before enumeration: it predicts whether exhaustive generation is affordable.

### 30.2 Enumerate constrained resource allocations

**Problem:** distribute 12 identical resource units among exactly three projects, where every
project receives between 2 and 6 units. Project order does not matter.

```cpp
const int units = 12;
long long allPartitions = Combinatorics::PartitionCount(units); // 77
long long feasible = 0;

Combinatorics::ForEachPartition(units, [&](const std::vector<int>& allocation) {
    // Partitions arrive in non-increasing order.
    if (allocation.size() == 3 && allocation.front() <= 6 && allocation.back() >= 2)
        ++feasible;
});
// feasible = 5; first feasible partition is (6,4,2)
```

Integer partitions model allocations of indistinguishable units to unlabeled recipients. If project
identity matters, each distinct ordering must also be counted or generated.

### 30.3 Count ways to group labeled objects

**Problem:** split eight distinct students into nonempty teams.

```cpp
const int students = 8;
long long exactlyThreeUnlabeled = Combinatorics::StirlingSecond(students, 3); // 966
long long exactlyThreeNamed = exactlyThreeUnlabeled
    * Combinatorics::FallingFactorial(3, 3);                                  // 5796
long long anyNumberOfTeams = Combinatorics::BellNumber(students);             // 4140
```

$S(n,k)$ counts partitions of $n$ labeled objects into exactly $k$ nonempty **unlabeled** blocks.
Bell numbers sum over every possible nonempty block count. Multiplying by $k!$ labels the blocks.

### 30.4 Analyze an integer through its prime structure

**Problem:** factor an integer and derive arithmetic properties from its prime exponents.

```cpp
#include <mml_ext/base/NumberTheory.h>

const long long value = 360360;
auto powers = NumberTheory::FactorizePowers(value);
// 2^3 * 3^2 * 5 * 7 * 11 * 13

long long divisors   = NumberTheory::DivisorCount(value);  // 192
long long divisorSum = NumberTheory::DivisorSum(value);    // 1572480
long long coprimes   = NumberTheory::EulerTotient(value);  // 69120
int mobius           = NumberTheory::MobiusMu(value);      // 0 (not square-free)
```

The same factorizer handles large 64-bit composites:

```cpp
std::uint64_t n = 1000000007ull * 1000000009ull;
bool prime = NumberTheory::IsPrime(n);       // false
auto factors = NumberTheory::Factorize(n);  // the two original primes
```

`IsPrime` uses deterministic Miller–Rabin over the full unsigned 64-bit range; factorization uses
Pollard rho and returns sorted factors with multiplicity.

### 30.5 Educational RSA-style encryption

**Problem:** connect primes, Euler's totient, modular inverse, and fast modular exponentiation in
a complete encryption/decryption round trip.

```cpp
const std::uint64_t p = 61, q = 53;
const std::uint64_t n = p * q;                         // 3233
const long long phi = (p - 1) * (q - 1);              // 3120
const std::uint64_t e = 17;
const std::uint64_t d = NumberTheory::ModInverse(e, phi); // 2753

const std::uint64_t message = 65;
std::uint64_t encrypted = NumberTheory::ModPow(message, e, n); // 2790
std::uint64_t decrypted = NumberTheory::ModPow(encrypted, d, n); // 65
```

This is an educational arithmetic demonstration, **not production cryptography**. Real RSA needs
large securely generated primes, padding, side-channel resistance, key validation, and audited code.

### 30.6 Synchronize repeating schedules with CRT

**Problem:** find the first time satisfying three repeating phase constraints:
$t\equiv2\pmod3$, $t\equiv3\pmod5$, and $t\equiv2\pmod7$.

```cpp
auto alignment = NumberTheory::ChineseRemainder({2, 3, 2}, {3, 5, 7});
// t = 23 mod 105: first alignment at 23, then every 105 time units
```

Non-coprime periods are also supported when their constraints agree modulo their gcd:

```cpp
auto sharedCycles = NumberTheory::ChineseRemainder({1, 4}, {6, 9});
// t = 13 mod 18

long long x, y;
long long g = NumberTheory::ExtendedGcd(6, 9, x, y);
// g = 3 = 6*(-1) + 9*(1); residue difference 4-1 is divisible by 3
```

An inconsistent system such as $t\equiv0\pmod2$, $t\equiv1\pmod4$ throws `DomainError`.
`ModInverse(a,m)` similarly requires $\gcd(a,m)=1$.

**Notes**

- `BinomialCoefficientReal` extends binomial range using floating-point log-gamma arithmetic; it is
  not an exact replacement for overflowing integer counts.
- Exact `long long` sequence limits (inclusive) are Fibonacci 92, Lucas 90, Catalan 35,
  Bell 25, Euler zigzag 23, tangent 12, and partition count 405. The next index throws
  `DomainError` before overflowing; Catalan 35 is 3116285494907301262. Stirling numbers
  are checked per requested entry, not restricted to a global row cutoff: diagonal and
  near-diagonal entries remain available in large rows. Multinomial totals are not
  narrowed to `int`.
- Enumeration callbacks expose every object and therefore inherit the combinatorial explosion.
- `Factorize(0)` and `Factorize(1)` return empty lists. Multiplicative functions require
  positive arguments. `NextPrime` throws `DomainError` if no larger prime fits `uint64_t`;
  it never wraps to a small prime. `MulMod` and `ModPow` require a nonzero modulus,
  while signed modular routines and CRT require positive moduli.
- Signed gcd/LCM and extended gcd accept minimum-integer inputs, but throw `DomainError`
  if their nonnegative result would be $2^{63}$. LCM, divisor sum, and the combined CRT
  modulus must fit `long long`; residues are normalized without overflowing.
- `Rational` supports the full signed numerator range, including `LLONG_MIN`, and a
  positive `long long` denominator after reduction. A minimum-integer denominator is
  accepted only when reduction produces a representable positive denominator. Arithmetic
  cancels exactly before range checks, and comparisons are exact even when signed
  cross-products would overflow, on compilers both with and without `__int128`.
  An unrepresentable reduced result throws `DomainError`; a zero denominator/divisor
  throws `DivisionByZeroError`.
- Runnable version: `Cookbook_Recipe30_CombinatoricsAndNumberTheory()` in
  [docs_demo_arithmetic_cookbook.cpp](../../docs_demos/mml_ext/docs_demo_arithmetic_cookbook.cpp).
