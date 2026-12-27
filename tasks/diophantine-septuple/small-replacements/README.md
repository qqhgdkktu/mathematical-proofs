# Small replacements in rational Diophantine sextuples from points of order three

**Mikita Aharodni · 27 December 2026 · Research preprint.** The existence of a rational Diophantine septuple remains open. This paper gives bounds in a specific construction, with unrestricted translating point.

[Paper (PDF)](small-replacements.pdf) · [LaTeX](small-replacements.tex) · [Results by base](bounds.csv) · [Exclusion witnesses](witnesses.csv) · [Lean](Orbit.lean) · [По-русски](#по-русски)

## Question and result

A Diophantine sextuple consists of six distinct nonzero rational numbers. The product of any two different entries plus one must be a rational square, possibly zero. The height of a reduced fraction is the larger of the absolute numerator and positive denominator. A position is replaceable if, after deleting it, the other five admit a new nonzero entry outside the original sextuple whose height is at most the least height of the original six. Write $D(B)$ for the number of such positions.

Removing an entry of least height from a septuple would give a sextuple with all six positions replaceable by that same entry. The conjecture that every sextuple satisfies $D(B)\le 1$ is open.

In the order-three construction of Dujella, Kazalicki, Mikić and Szikszai, bound the heights of two entries of the base triple by 2,000. The third entry and all three moving entries have no imposed height bound. Up to permutation and simultaneous sign change, there are exactly 355 base triples. For every admissible rational orbit the following upper bounds hold.

| Upper bound on replaceable positions | Bases |
| ---: | ---: |
| 0 | 239 |
| 1 | 107 |
| 2 | 8 |
| 6 | 1 |

Thus **346** bases satisfy the proposed bound. **354** exclude a common seventh entry of this small height. For row 165 the sole surviving candidate is 33/56 on the base (−375/224, −256/175, 399/800), up to simultaneous negation. An orbit through zero explains its survival. It gives no valid septuple. Section 6 proves that no position is replaceable in the infinite family $V_n$. Larger seventh entries remain outside these conclusions.

Proposition 3 is independent of the height cutoff. Only finitely many sextuples containing any fixed triple have a small replacement. A second finiteness statement for a fixed pair requires two **distinct** replacement values.

## Reproduction

Run in this directory on a 64-bit machine with Python 3.10 or later (assertions enabled), a C++17 compiler and `shasum`. No network access or external data are used. The recorded run used Python 3.14.2 and Apple Clang 21.0.0. The optional full run also needs cypari2 (tested with 2.2.9) and the standard library of Lean 4.36.0.

```sh
sh verify.sh --quick
sh verify.sh
SAGE_PYTHON=python3 LEAN=lean sh verify.sh --full
```

Set `SAGE_PYTHON` to a Python interpreter with cypari2 and `LEAN` to the Lean 4.36.0 executable. The default compiler and main Python interpreter can be overridden with `CXX` and `PYTHON`. Run each mode separately. The full mode includes the earlier checks. To rebuild the paper independently use `tectonic small-replacements.tex` in a separate copy. The manifest covers the distributed PDF, whose build metadata may vary.

1. The quick check verifies [SHA-256 hashes](SHA256SUMS), regenerates the 449 base and candidate pairs from [the supplied triples](bases.txt) and compares the output with both CSV files and [the census log](census.log). [An independent implementation](audit.py) enumerates square roots and adds elliptic curve points over finite fields. [The table check](tables.py) reconciles the TeX tables with the CSV files and checks the exceptional orbit, the height cutoffs and the examples in Section 6.
2. The default check also enumerates [74,119,371 pairs](pairs.cpp) and recovers 355 bases from [823 filtered quartics](enumerate_bases.py) by the rational root theorem.
3. Full mode checks the strict height boundary at 2,000, repeats the enumeration without cancelling the extraneous linear factor and [factors 507,682 polynomials in PARI](pari_audit.py). It then compiles [Orbit.lean](Orbit.lean) and compares the axiom audit with [lean.log](lean.log).

In [bounds.csv](bounds.csv), H is the least base height, initial is the number of candidate fractions and bound is the final upper bound on positions. In [witnesses.csv](witnesses.csv), miss is the one-based index of the incompatible base entry or zero if none. The two prime columns give certificates that at most one or at most two of the three moving entries can work, respectively. A zero in a prime column denotes an unused or unavailable certificate. The search tests primes from 5 through 499, skipping those outside Lemma 4. The largest prime used in a certificate is 73.

## Scope of verification

Lean checks the two-position implication, three algebraic identities or implications, and two finite tests for the example. Only the standard axioms `propext`, `Classical.choice` and `Quot.sound` occur. The general enumeration, the elliptic-curve arguments and the finiteness proof are outside the formalization. OpenAI Codex assisted with the mathematics, writing and computations. The numerical cross-checks are internal. There has been no external peer review.

The [FrontierMath question](https://epoch.ai/frontiermath/open-problems/diophantine-septuple), [the order-three construction](https://doi.org/10.1093/imrn/rnv376), the [height census](https://rstation.ai/problems/diophantine_septuple/papers/9/v1), [earlier orbit results](https://rstation.ai/problems/diophantine_septuple/papers/235/v1) and [almost-septuples](https://rstation.ai/problems/diophantine_septuple/papers/264/v1) are discussed in the paper. All tables and programs here were generated for this study.

## По-русски

[Статья](small-replacements.pdf) рассматривает шестёрки, полученные с помощью точки порядка три. Высота двух чисел исходной тройки ограничена 2000, остальные четыре числа могут иметь любую высоту. Для 346 из 355 троек заменить можно не более одной позиции, если новое число по высоте не превосходит наименьшее из исходных шести. Для 354 троек исключено общее седьмое число такой высоты. [Строка 165](bounds.csv) оставляет кандидата 33/56 с точностью до общей смены знака. Существование семёрки остаётся открытым. Проверка полного расчёта описана [выше](#reproduction).
