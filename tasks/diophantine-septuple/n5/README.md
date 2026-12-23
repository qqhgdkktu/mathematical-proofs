# Two extensions of a quadruple and a fully irregular Diophantine sextuple

**Mikita Aharodni · 24 December 2026 · Research note for technical review**

**Partial result. The general rational Diophantine septuple problem is open.** Which pairs of rational numbers can extend a quadruple from the sextuple below and form a regular quintuple with a specified triple? Of the 60 choices, exactly four admit nonzero pairs. Each pair is unique up to order, with no height restriction. Theorem 3a gives the proof.

For this face of N5, any seventh entry must have absolute reduced numerator above 10²⁰ with at least twelve distinct prime factors. The denominator is unrestricted. Existence for this fixed sextuple remains undecided.

[Paper](n5.pdf) · [LaTeX](n5.tex) · [Input](input_row.py) · [Parity certificates](cover.csv) · [Uniqueness check](rigidity.py) · [SageMath audit](audit/notes.txt) · [Lean](Midpoints.lean) · [По-русски](#по-русски)

## Which quadruples admit a regular quintuple with two new entries?

Use the following order for the six entries of A.

```text
1  -80993/266500       2  -63545625/272489444     3  17917/25740
4   14432/14625        5   3276/2255              6  1089759500/480464127
```

Choose four entries B and two distinct nonzero rationals outside B. Each new number must extend B. We ask whether the two new numbers and three members of B can form a regular quintuple in the sense of equation (3). Theorem 3, pages 6–9, answers this question for all 15 choices of B, without a height bound.

| Choice of B | Answer | Evidence |
|---|---|---|
| 1234, 1235, 1245, 1345 | Yes | In each case add the missing member of 12345 and −171988/263835. |
| 1236, 1246, 1256, 1346, 1356, 1456, 2345, 2346, 2356, 2456, 3456 | No | All four choices of the original triple are excluded for each B. |

Equivalently, B must contain entry 1 and omit entry 6. The answer stays the same if the two new numbers must also work with one another. The four witnesses use a single six-element set and the same regular quintuple formed by entries 2 through 5 and −171988/263835. This last number fails against entry 6.

**Prescribing the triple.** The 54 parity obstructions leave six markings (T, d), where d is the fourth entry. Theorem 3a, pages 10–13, determines every unordered pair for the six.

| T | d | Only possible pair, allowing zero |
|---|---|---|
| 135 | 2 or 4 | 0 and −171988/263835 |
| 234 | 1 | entry 5 and −171988/263835 |
| 235 | 1 | entry 4 and −171988/263835 |
| 245 | 1 | entry 3 and −171988/263835 |
| 345 | 1 | entry 2 and −171988/263835 |

**Five fixed entries.** Suppose two new nonzero numbers both extend the same five entries H and form a regular quintuple with a triple T inside H. The two remaining anchors in H must allow that same T. The four nonzero rows have different triples. This excludes all 60 choices of (H,T). The conclusion still requires regularity.

## How to verify the classification

Python 3.10 or later with the standard library suffices. Run the following in the extracted directory with assertions enabled.

```sh
python3 -B cover.py
sh run.sh cover
```

The first command verifies [54 contradictions](cover.csv), four witnesses and two boundary cases. The second also rejects six corrupted certificates, regenerates the certificate table, proves uniqueness for the six remaining markings and checks two controls for Proposition 6. The [search](derive.py) subdivides residue discs. The [checker](cover.py) chooses a nearest root and uses the possible valuations and unit residues. Both use the same exact conic parametrization. The [prime certificates](lucas.csv) establish the required factorizations by trial division and orders modulo the proposed primes.

A row is indexed by the digits of T and the fourth entry. Each identity has the form `place=hexadecimal_mask.bit`. The real place is encoded by −1. The seven local square classes are packed from the least significant block, with bit order as on page 8. The sum of the bits is odd while every generator of every global class contributes even parity. In the case (136,5), 48 patterns over the 29-adic field are reduced to 12, 10, 4 and 0 by the four successive squares. The last condition retains information lost by multiplying two squares together.

The [rigidity computation](rigidity.py) reduces each global system of square classes to two possibilities exchanged by a change of sign. It then verifies six split genus-two descents, each with a five-dimensional kernel before removing the four dimensions of rational two-torsion. The local logarithms give the complementary rank lower bounds and isolate the reference points.

### Independent recomputation of the classification

A separate AI-assisted implementation in [SageMath 10.10](audit/notes.txt) uses exact factorization and different local bases. It computes the logarithms by interpolation of rational functions in place of divisor addition. It reproduces all 54 exclusions, the six rank-one calculations and the residues 13, 2, 23, 47, 24 and 12 in the order of the table on page 11. It covers Theorem 3a. The full numerator computation has a separate verification procedure. Run these optional checks from the package root in an activated SageMath environment.

~~~sh
python3 -B audit/read.py
python3 -B audit/affine.py
python3 -B audit/rank.py
python3 -B audit/rest.py
~~~

## Other results and their checks

* **Theorem 1, pages 1 and 18–22.** None of the 98 regularity equations of sizes three through six can hold in a septuple containing A. The [finite rational check](regular.py) tests 111 distinct candidates. The graph argument excludes eleven or fewer prime factors in the normalized numerator. Two divisor tests then exclude every reduced absolute numerator up to 10²⁰.
* **Theorem 2, pages 2–5.** The [169 selected models](witnesses.csv) give [rank bounds on isogenous curves](dual.csv) and torsion checks. These exclude 52 marked regularity cases and 36 cases for a different prescribed difference of elliptic points. For [65 original models](quotients.csv) the [rank test](ranks.csv) also runs directly in PARI. Theorem 3 recovers all 52 regularity exclusions and adds (136,5) and (146,2).
* **Proposition 4 and Corollary 5, pages 14–15.** In any septuple, a suitably chosen triple gives at least four nonsingular genus-five configurations. For a hypothetical extension of A, [all 120 indexed configurations](degen.py) with the triple chosen from A are nonsingular. The parameter of the curve can vary.
* **Proposition 6, pages 16–17.** A rational Diophantine 7-tuple exists if and only if two conic parameters satisfy the common midpoint, square and distinctness tests stated there for some admissible quintuple and midpoint parameter. The [two controls](moving.py) show why the zero exclusion and the last edge both matter. The reduction does not bound the varying parameter.
* **Formal scope.** [Lean 4.36.0](Midpoints.lean) checks fourteen auxiliary statements. The [axiom report](lean.log) contains only `propext`, `Classical.choice` and `Quot.sound`. The main theorems, local certificates, ranks and enumerations are outside that formalization.

## Reproduction

The complete local run used Python 3.14.2, Apple Clang 21 with C++20 and unsigned 128-bit integers, GMP 6.3.0 with its C++ interface, PARI/GP 2.17.4 through cypari2, and Lean 4.36.0 with Std. The paper was built with Tectonic 0.17.0. No external data are required for the main results.

```sh
shasum -a 256 -c SHA256SUMS
sh run.sh all
python3 -B degen.py
mkdir -p build
tectonic --outdir build n5.tex
```

Set `PYTHON`, `CXX`, `LEAN`, `PARI_PYTHON` and `GMP_PREFIX` if needed. The last variable denotes the installation prefix containing `include` and `lib`. The default for both Python executables is `python3`. Set `PARI_PYTHON` to the Python executable in a SageMath environment with cypari2 if it is installed separately.

The individual commands are `sh run.sh cover`, `quick`, `lean`, `ranks`, `height` and `graphs`, each with the same prefix. The runner compares regenerated tables and the axiom report byte for byte. The two graph programs use the same input but different divisor checks. They agree on all 226 graphs. The two gap tests share [one enumerator](height.cpp) and use different differences and tables. A [second enumerator](budget.cpp) derives the local costs by residue enumeration, visits primes in numerical order and checks the counts before the gap tests.

The [reference log](checks.log) gives the observed counts. The budget line reports 213,961,734 positive normalized magnitudes, 17,040,186 signed values after the character tests, 178,737 after the extra costs and 902,032,384 divisors with multiplicity. Multiplication by 540 and 972 yields the two gap-test volumes. Both runs leave zero survivors. These volumes count divisor assignments, not distinct fractions.

## Data sources and optional checks

The [FrontierMath problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) allows mixed signs and the square zero. The N5 example is due to selmer_weaver in [paper 232, version 1](https://rstation.ai/problems/diophantine_septuple/papers/232/v1). The six signs in A follow the data of [paper 233, version 1](https://rstation.ai/problems/diophantine_septuple/papers/233/v1). The translation criterion is discussed in [paper 40](https://rstation.ai/problems/diophantine_septuple/papers/40/v4). The prime-sign calculation develops [paper 254](https://rstation.ai/problems/diophantine_septuple/papers/254/v1) and the unpublished note *Prime signs in rational Diophantine extensions*. The proof and both implementations are included here.

For the comparison in Section 6 and the separate cubic construction in Section 10, use the [paper 233 supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_233/versions/1/supplement) as a ZIP and the file `data/sextuples.csv` from the [paper 109 v2 supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_109/versions/2/supplement). The script checks the hashes of both data files before computing.

```sh
mkdir -p build
python3 -B auxiliary.py /path/to/233.zip /path/to/data/sextuples.csv > build/catalogue.log
cmp catalogue.log build/catalogue.log
```

AI tools contributed to the mathematics, code and exposition. The note has not undergone external peer review.

## По-русски

Общая задача о рациональной диофантовой семёрке остаётся открытой. На с. 6–13 разобраны все 60 способов выбрать тройку и четвёртое число из указанной шестёрки N5. Два новых числа должны подходить к исходной четвёрке и образовывать с выбранной тройкой регулярную пятёрку. В четырёх случаях существует ровно одна неупорядоченная ненулевая пара. В двух случаях единственная пара содержит запрещённый ноль. В остальных 54 случаях пар нет. Проверка без ограничений на высоту запускается командой sh run.sh cover.

Ни для одной пятёрки из этих шести чисел нет двух общих ненулевых продолжений, образующих регулярную пятёрку с тройкой исходных чисел. На с. 16–17 дан критерий для произвольной семёрки без условия регулярности. Остаётся охватить все значения параметра.

Если ко всей шестёрке можно добавить седьмое число, модуль числителя его несократимой дроби превышает 10²⁰, а сам числитель имеет не менее 12 различных простых делителей. Ограничения на знаменатель нет. Доказательство и описание вычислений приведены на с. 18–22.
