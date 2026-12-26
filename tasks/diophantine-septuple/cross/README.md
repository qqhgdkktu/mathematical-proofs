# Pair coverage and positive rank in the Diophantine septuple problem

**Mikita Aharodni · 26 December 2026 · Research note for technical review**

Can seven distinct nonzero rationals make all 21 products of two different entries plus one rational squares? The existence problem remains open. This note gives necessary conditions, allowing both signs and the square zero.

[Paper, thirteen pages](cross.pdf) · [LaTeX](cross.tex) · [Companion proof](joint.pdf) · [Row data](rows.csv) · [Lean](Cross.lean) · [По-русски](#по-русски)

## Results

A marking selects a distinguished pair and two unused entries. The other three entries define an elliptic curve. A marking can be chosen in ten ways for a given pair.

- **Theorem 5, pages 11–12.** Fix any rational Diophantine sextuple and vary the proposed seventh number. Only finitely many candidates pass more than 114 of the 210 groups of three tests. Infinitely many pass exactly 114 while failing all six new square conditions. Of those 114 groups, 90 leave the candidate entirely out of their three tests, and 24 accept products of nonsquares. The proof uses [Faltings’s theorem](https://doi.org/10.1007/BF01388432) and gives no height bound. This count of passing tests is different from the count of genus-five curves.
- **Theorem 1, pages 1–6.** Every pair of a hypothetical septuple can be distinguished on a genus-five cover with a rational point. A particular genus-one quotient has positive rank. Seven selected markings recover all 21 square conditions. The seven groups still contain 21 scalar tests.
- **Theorem 3, page 7.** At least 123 of 210 markings have genus five. This increases to 125 with no zero pair and to 143 with no regular five-set. The proof compares integrals across different triples. See the [companion source](joint.tex) for the sign lemma and the earlier bounds of 120 and 135. The counts concern markings, so isomorphic curves may occur more than once.
- **Theorem 4, pages 8–10.** Any rational extension of a row in [the 4,388-sextuple census](https://rstation.ai/problems/diophantine_septuple/papers/109/v2) must give at least 198 genus-five markings. The other markings have a split first quadratic. All 210 two-form quotients have positive rank in this conditional statement. No height restriction is applied to the seventh number. The finite input list does not exhaust rational sextuples.

The point-count argument uses [Mazur's torsion theorem](https://www.numdam.org/article/PMIHES_1977__47__33_0.pdf). The selected two-form quotients have infinitely many rational points once the five fibers satisfy Lemma 2. A rank obstruction would require independent control of how the quotient varies with the proposed extension.

## Reproduce the results

Run from the extracted directory. The general enumeration needs only Python 3.10 or later, without optimization flags.

```sh
sh verify.sh --general
```

For the complete check use Lean 4.36.0 on PATH and a Python environment with SymPy, gmpy2 and cypari2 against PARI. The tested versions were Python 3.13.18, SymPy 1.14.0, gmpy2 2.3.2, cypari2 2.2.9 and PARI 2.17.4. Set SAGE_PYTHON to the absolute path of that interpreter if different from python3.

Download the [version 2 supplement of paper 109](https://rstation.ai/api/v1/papers/diophantine_septuple_109/versions/2/supplement) separately. Only its data/sextuples.csv member is needed. The original SHA-256 digest is `d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496`. The scripts reject altered input. In a fresh copy one can run the following commands.

```sh
shasum -a 256 -c SHA256SUMS
curl -fLsS https://rstation.ai/api/v1/papers/diophantine_septuple_109/versions/2/supplement -o census.zip
unzip -p census.zip data/sextuples.csv > sextuples.csv
sh verify.sh sextuples.csv
```

The check writes temporary files and compares recomputed results with the included logs. To typeset the note separately run `tectonic cross.tex` in a working copy. A new PDF build may have a different timestamp.

## Evidence and limits

- [threshold.py](threshold.py) checks the score formula for all 877 partitions into square classes, both with and without a zero among the 15 fixed pairs. It also checks the list of 46 curves for scores above the threshold away from reciprocal candidates. On row S3573, the extra number 11305/17882 passes 114 groups while failing every new pair. [Exact output](threshold.log).
- [counts.py](counts.py) propagates the signs of derivatives after each branch. The [witnesses](counts.log) are in lexicographic five-set order. Codes ±2 mean positive R, ±1 mean regular, with the sign of phi in each case. Code 0 means negative R and 3 means both R and phi vanish. [second.py](second.py) filters forward in omitted-pair order. The [fourteen minima](second.log) agree in these two finite relaxations. The assignments need not be realized by actual numbers.
- [ledger.py](ledger.py) uses rational arithmetic and SymPy. [check.py](check.py) uses PARI with a weaker preliminary filter, retains opposite signs, and also checks common roots at L = 1. Compare [first log](ledger.log) and [second log](check.log). In [rows.csv](rows.csv), T|xy uses indices 1 through 6 of the input row. An omitted index and the hypothetical new entry are unused. The seven exceptions of S4133 are on page 8. [dup.py](dup.py) and [its log](dup.log) check the zero-pair case separately by tripling.
- [choices.py](choices.py) checks the real-order example, all 24 cases of the zero-pair selection, the absence of double counting in either orientation, the minima and every row total. See [output](choices.log).
- [Cross.lean](Cross.lean) proves recovery for all eight switch choices in formula (14) with the specified nonzero divisors, the leading-square identity, the elimination identity and the bound of 114 under the cardinality assumptions of Section 10. The [axiom report](cross-lean.log) covers six declarations. The geometric reasoning, the rank argument and the enumerations have not been formalized in Lean.

The [FrontierMath question](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) and earlier notes [255](https://rstation.ai/problems/diophantine_septuple/papers/255/v1) and [256](https://rstation.ai/problems/diophantine_septuple/papers/256/v1) provide context. AI tools assisted the mathematics, code and writing. No external peer review has taken place.

## По-русски

[Статья](cross.pdf) и [предыдущая работа](joint.pdf) рассматривают необходимые условия для рациональной диофантовой семёрки. Для каждой пары можно подобрать тройку, дающую кривую рода 5 с рациональной точкой. Из 210 разметок годятся как минимум 123. Оценка 198 относится только к гипотетическим продолжениям 4 388 конкретных шестёрок. Отдельный результат на страницах 11–12 касается самих проверок. Для каждой фиксированной шестёрки лишь конечное число кандидатов проходит больше 114 групп. Ровно 114 групп проходят бесконечно многие кандидаты, у которых проваливаются все шесть новых пар. Общий вопрос остаётся открытым.
