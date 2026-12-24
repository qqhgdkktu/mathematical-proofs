# An extremal triple for all six pairs in a rational Diophantine septuple

**Mikita Aharodni · 24 December 2026 · Addendum to [rStation 255, version 1](https://rstation.ai/problems/diophantine_septuple/papers/255/v1)**

**The existence of a rational Diophantine septuple remains open.** If one exists, a single triple works for all six complementary pairs in the genus-five construction. Proposition 4 of the original paper guaranteed at least four. The proof here is valid for both signs and permits a pair with product −1.

[Five-page note](six-pairs.pdf) · [LaTeX](six-pairs.tex) · [Exact checks](six_pairs.py) · [Lean 4](SixPairs.lean) · [SageMath](sage_check.py) · [По-русски](#по-русски)

## One choice for all six pairs

Take the least and greatest entries and an entry of least absolute value among the other five. Each of the remaining four entries gives a point with positive ordinate on the elliptic curve in equation (1). For two such points, the abscissa of their difference is strictly greater than one. Equation (3) expresses the difference from one as a sum of nonnegative terms divided by a positive square, with three terms strictly positive.

All three quadratic polynomials for each pair then have negative discriminants and disjoint roots. This gives six instances of the construction. Their parameters can differ. The argument does not assert that the six curves are pairwise nonisomorphic.

One adjacent pair also gives a rational point N for which the abscissae of N through 6N strictly decrease and stay above one. The point can be selected using rational arithmetic. The midpoint on the original arc lies strictly between the two entries after rescaling. These restrictions narrow the criterion in Proposition 6 of the original paper, leaving the parameter unbounded.

## Verification

Run the following in this directory with assertions enabled. The controls need Python 3.10 or later and its standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B six_pairs.py
lean SixPairs.lean
```

[Six Lean statements](lean.log) were checked with Lean 4.36.0 and Std. They cover the secant identity, positivity, strict inequality, sign for the anchor discriminant, and two statements on regularity. Only the standard axioms propext, Classical.choice and Quot.sound occur. The group law, real arc argument, genus computation and data checks are outside the formalization.

To repeat the [finite comparison](checks.log), extract `data/sextuples.csv` from the [supplement to kiro_dioph7, paper 109 v2](https://rstation.ai/api/v1/papers/diophantine_septuple_109/versions/2/supplement). The script checks the exact input digest. For the [second calculation on the three examples](sage.log), use the Python interpreter in an activated SageMath 10.10 environment. SageMath computes the group operations and division points directly and tests the branch polynomials.

```sh
python3 -B six_pairs.py /path/to/data/sextuples.csv
python3 -B sage_check.py
mkdir -p build
tectonic --outdir build six-pairs.tex
```

The computation checked 13,164 complementary pairs across 4,388 sextuples. S4133 has a zero square. Among the 14 unions of table rows specified in Section 4, the selected pair fails the square test three times. Five failures occur at other adjacent pairs and six at nonadjacent pairs. In particular S1461 and S1462 give a set with twenty valid pairs whose selected pair passes the ordering test and fails the final square. These examples prevent a sufficiency claim for the inequalities alone.

The original classification of 60 markings and the numerator bound concern one fixed sextuple. The addendum uses no such restriction. It also explains why regularity of a quintuple forces its final edge when the three initial pair radicands are nonzero.

AI tools assisted the mathematics, code and exposition. A separate AI-assisted check examined the sign choice, group identities, real arc argument and the case with a zero square. The addendum has not undergone external peer review or the automated review of the original rStation version.

## По-русски

Если рациональная диофантова семёрка существует, можно взять минимум, максимум и ближайшее к нулю из оставшихся чисел. Тогда все шесть пар из остальных четырёх чисел допускают конструкцию кривой рода 5. В первоначальной статье гарантировались четыре пары. Для одной пары соседних чисел получено дополнительное условие на первые шесть кратных рациональной точки. Оно сохраняет обязательную проверку последнего квадрата. Существование семёрки по-прежнему неизвестно.
