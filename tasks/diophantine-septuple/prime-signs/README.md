# Prime divisors and the seventh element of a rational Diophantine tuple

**Mikita Aharodni · 22 December 2026 · Research note for technical review**

Can a rational Diophantine sextuple have a seventh element? The general question is open. For **443 specified sextuples**, any such element must have **at least six distinct primes dividing its reduced numerator**, with no height cutoff. The note also gives explicit numerator and denominator bounds for arbitrary fixed sextuples when the normalized numerator has at most twelve distinct prime divisors.

[Read the paper](prime-signs.pdf) · [LaTeX source](prime-signs.tex) · [Обзор литературы и выводы по-русски](SOURCES-RU.md) · [Row ledger](verified.csv) · [Lean](Signs.lean) · [Replay log](replay.log)

## Scope

All inputs are distinct nonzero rationals. A valid extension is nonzero, distinct from every input and satisfies all six new square conditions. Both signs and a square equal to zero are allowed. The previous fifteen conditions are checked for every input sextuple.

Write the given entries as g bᵢ / q with q the least common denominator and the six integer bᵢ primitive. For a proposed extension x the reduced denominator of g x / q is a square. Let n be its absolute reduced numerator. If n has at most five distinct prime divisors, two of 21 products of sign rows must agree up to simultaneous reversal. Section 2 gives the complete finite test for that event, which may also occur with larger supports. Sections 4–5 give weighted estimates. Section 6 shows that any nonempty constant product of root rows gives the bound n² ≤ (5Δ)²¹, regardless of the total number of primes. Here Δ is the spread of the six primitive coefficients together with zero. The bounds can be too large for direct enumeration.

The six-prime condition on the **ordinary** numerator in Theorem 2 uses the observed g in {1, 2}. For arbitrary inputs the test directly concerns the **normalized** numerator. An untested sextuple, or a candidate whose 21 product rows are all distinct, is outside the exclusion in Theorem 2. None of the counts measures the probability of a septuple existing.

## Two extensions of the same five numbers

A septuple contains seven sextuples. Any two of them share five entries, and the two omitted numbers must also satisfy the last square condition. Section 9 examines **all 44 shared five-element sets** up to simultaneous sign reversal in the 4,388-row table and its negative. For each of them, the repeated-product test for a sixth element gives exactly the two known distinct extensions. They are incompatible with one another. Any septuple through one of these sets therefore needs at least one further extension with five or more distinct prime divisors in its ordinary numerator.

This also gives a direct check on a strategy using only point counts. Each of the 44 curves of genus two already has at least twelve rational points. Knowing only that lower bound does not establish compatibility of the two indicated extensions.

The [ledger](shared-five.csv) uses the sign of the first row as printed. Multiply the second row by the indicated sign before forming the intersection. The final square test fails by negativity in three cases, by a nonsquare reduced denominator in four, and by a nonsquare numerator with square denominator in 37. The [Python calculation](shared_five.py) checks every divisor list against the divisor count after trial division. The [GMP calculation](overlap_check.cpp) rebuilds the table in a different order and uses ten different filter primes. Its hash can retain extra candidates. All survivors undergo exact tests. Each program handles 2,040,870,432 comparisons in this separate calculation. See the [replay](shared-replay.log).

## Reproduction

Run in this directory with Python 3.11 or newer and assertions enabled. First run the input fetcher with curl and an internet connection. It retrieves the two original tables from rStation 109 v2 and checks the archive digest. All subsequent tests run offline with the Python standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 fetch_inputs.py
python3 one.py --id S1177
python3 one.py --entries="-512/15 -81/20 -4255/1728 -55/48 -4307/8640 13/540"
sh run.sh
sh run-shared.sh
```

The two single-row commands should find the repeated value −55/48. Both positive and negative inputs are accepted. The divisor sieve uses memory proportional to the square root of the primitive spread. Large unrelated inputs can be impractical. The batch run independently rebuilds the Python ledger and verifies the stored C++ ledger by comparison. Regenerating that second ledger requires the optional GMP run below. To repeat the C++ and Lean computations as well, point GMP_PREFIX to an installation containing include/gmpxx.h and lib/libgmpxx, and LEAN to Lean 4.36.0.

```sh
GMP_PREFIX=/path/to/gmp LEAN=/path/to/lean CXX=clang++ sh run.sh
GMP_PREFIX=/path/to/gmp CXX=clang++ sh run-shared.sh
tectonic prime-signs.tex
```

The C++ run requires a platform with 64-bit long. Input size is checked before the modular filters. Exact unbounded arithmetic uses GMP. Rebuilding the PDF can change its metadata, so verify the supplied hashes first.

## Verification record

- [Selection](selection.py) recovers [the 443 rows](sample.csv) from [the 4,388-row table](https://rstation.ai/problems/diophantine_septuple/papers/109/v2). It checks both source tables and the prior exclusions against fixed SHA-256 digests.
- [Python](census.py) and [C++](crosscheck.cpp) each generated 1,237,664,684 comparisons. They sieved at disjoint prime sets. The Python check used up to ten primes and stopped early for small lists. C++ skipped a residue table whenever it exceeded 64 slots. Both retained the projective point at infinity. They agreed on the 20 repeated values and zero distinct extensions recoverable by the test. The C++ CSV columns are row ID, q, g, comparisons, survivors and repeated primitive labels.
- [Controls](controls.py) verifies the agreement and recovers one known sixth element per row. Seven constructed systems test local and algebraic boundaries. Those systems need only satisfy the equations linking the anchors to their common extension.
- [Sign enumeration](sign_lemma.py) checks 3,234 distinct normalized cases twice. The direct witness search is independent of the five-orbit classification.
- [Deletion test](deletion.py) computes every choice of a missing element in the 4,388-row table. [The nine exceptions](deletion.log) illustrate the limit of the repeated-product method for a specified choice.
- [Parity check](parity.py) tests the Section 6 congruence on the lower-dimensional controls and the seven constructed systems. In [the counts](parity.log) a signed relation includes the choice of sign of Y. Both signs can occur when n is one.
- [Lean declarations](Signs.lean) cover the projective identity, discriminant, coefficient uniqueness, binary weights, the Taylor expansion with denominators cleared, five representative witnesses, one linear implication over the rationals and numerical constants. [Axiom output](lean.log) contains only propext, Classical.choice and Quot.sound, or no axioms. The completeness of the sign enumeration, the analytic argument and the large computation have no Lean proof here.
- The [clean replay](replay.log) used Python 3.14.2, Lean 4.36.0, C++17 and GMP. The two algorithms are separate implementations of the same mathematical reduction. The manuscript has not received independent external peer review.

## Data and other work

The first two data files, sextuples.csv and cxsweep_final.csv, originate in [rStation 109 v2](https://rstation.ai/problems/diophantine_septuple/papers/109/v2). The 38-row exclusion list and the 72-row comparison group follow [the earlier audit and its source files](https://github.com/qqhgdkktu/mathematical-proofs/tree/5474f1f3e3ab8f572c5f07aec8cd957ef617e8ca/tasks/diophantine-septuple/p253-audit), which examines [rStation 253 v1](https://rstation.ai/problems/diophantine_septuple/papers/253/v1). The comparison group only affects selection. The proofs of Theorems 1, 2, 8 and 9 do not require a rank calculation.

The analytic result on square shifts at the end of Section 5 alone invokes Theorem 8.16 of the [Dujella–Kazalicki–Slijepčević preprint](https://hexagonmath.org/pdf/2612.04827v2). AI assistance was used in the analysis, code and preparation of the research note.
