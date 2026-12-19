# Can the rank criterion for V₁₃ be used throughout the elliptic orbit?

**Yes. For every odd index of absolute value at least three, one specialized rank of three suffices to rule out a rational Diophantine septuple containing the sextuple.** An extension would force all eighteen ranks to rise from three to at least four. Complementary pairs have equal ranks, leaving at most nine distinct tests. Whether a rank of three always occurs remains open in this work.

Mikita Aharodni · 20 December 2026 · Research preprint for technical review

[Preprint, 20 pages](orbit.pdf) · [LaTeX](orbit.tex) · [Curve selection](choose.py) · [Verification](verify.sh) · [Lean 4](Lattice.lean) · [По-русски](#ru)

## Scope of the theorem

Take $P=(0,53460)$ and $S=(1296,15876)$ on $E_0$ given by $Y^2=(X+2673)(X-972)(X-1100)$. For $h$ as above put

$$
u_k=X(hP+kS)/1485,\qquad V_h=\{-55/36,-27/20,5/9,u_0,u_1,u_2\}.
$$

A seventh entry is a nonzero rational $\xi$ outside $V_h$ such that $1+t\xi$ is a rational square for every $t$ in $V_h$. Negative entries and zero squares are allowed. There is no height cutoff. The general [rational Diophantine 7-tuple problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) also allows sextuples outside this family.

The four anchors are $(-55/36,-27/20,5/9,0)$ in this order. A pair of indices $ij$ selects two anchors and one of six curves in §2. The shift $k$ selects the outer value $u_k$. Theorem 2 gives the full group over each indicated function field,

$$
\mathcal B_{ij}(K_{ij}(E_0))\simeq\mathbb Z^3\oplus\mathbb Z/2\mathbb Z.
$$

The three initially marked sections have index two modulo torsion. There is a section $R$ with $2R=Q_+-Q_-$. The sections $Q_0,R,Q_+-R$ have Gram matrix $16I_3$ and form a basis modulo torsion. At every admissible specialization the three marks remain independent. Extra independent points can still appear after specialization. In particular, finding a half of the difference does not give a fourth independent point.

## Which curve to try first

Replace $h$ by $-h$ if necessary to have $h\equiv1\bmod4$. This leaves the sextuple unchanged and interchanges shifts 1 and 2. Run the selector with either sign.

~~~sh
python3 choose.py 13
python3 choose.py 17
~~~

| Oriented index modulo 12 | Odd descent bound | Equal-rank companion |
| --- | --- | --- |
| 1 | $B_{03,1}$ | $B_{12,1}$ |
| 5 | $B_{02,2}$ | $B_{13,2}$ |
| 9 | $B_{02,1}$ | $B_{13,1}$ |

The program also uses the classes modulo 48 in §11. It gives a shortlist, with no numerical rank calculation. For example, at $h=17$ it identifies the pairs $(02,13)$ at shift 2 and $(01,23)$ at shift 1. Their specialized upper bounds still require work.

For $b_n$ defined in §12 by the image of the $2^n$-Selmer group in the 2-Selmer group, the indicated odd bounds must all be at least five if a seventh entry exists. The even bounds in the same section cannot fall below four. A bound of three on any one curve settles that sextuple. The parity calculation concerns Selmer bounds and uses no finiteness conjecture on the Tate–Shafarevich group. It leaves the parity of the actual rank undetermined in general.

## Evidence and limits

| Argument | Reproducible calculation |
| --- | --- |
| §§3–5. Uniform independence | [Anchor group](../quartic13/anchor.py), [sieve](sieve.py), [logarithms at 103](primary.py) and [second implementation](primary_sage.py). The 46 exceptional classes modulo 824 give 138 labelled lifts. All are covered by [62 supplementary cubics](exceptions.csv), checked by [SageMath](auxiliary.py) and [division polynomials](repro.py). |
| §6. Complementary pairs | [Symbolic identities](complementary.py) for the isogeny and trace. The two compositions are multiplication by four. |
| §§7–9. Generic upper bounds | [Two-isogeny descent](generic.py), [78 functions](data/), [support check](supports.py) and [1,396 comparisons](residues.py). The six matrix ranks are 8, 13, 8, 13, 14 and 7. |
| §§10–12. Parity | [Local identities](parity_check.py), [128 ordinary and two analytic disks](classification.py) and [uniform subdivision](uniform_disks.py). [Tate’s algorithm](tamagawa.py) checks 80 examples at five primes. These examples serve as cross-checks. The proof uses local identities and full residue classes. |
| §§13–14. Basis and index | [Division by two](halving.py), [second halving algorithm](halving_exact.py) for all 48 choices of curve, signs and half, and [height identities](heights.py). The intersection arguments are geometric. |

The [fixed case at 13](../exact13/exact.pdf) is a separate arithmetic upper bound. The present generic upper bound does not depend on it. Earlier papers treat [indices 3 to 11](../quadratic3457/quadratic.pdf) and [index 15](../three-quotients/quotients.pdf). The earlier conditional statement at 13 in the latter paper was superseded by the fixed-case calculation. See also the [anchor proof, Lemma 2](../unbounded/extensions.pdf) and the [function-field obstruction with three constants](../genus-one/translations.pdf).

## Reproduction

Keep the sibling directory **quartic13** in place. The archive includes the required modules. From this directory use Python 3, a SageMath 10.10 Python interpreter and Lean 4.36.0 with the standard library. The verifier accepts executable paths via PYTHON, SAGE_PYTHON and LEAN. It runs offline with assertions enabled and compares fresh output against the [saved logs](results/).

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh all
~~~

The modes **quick**, **sage** and **lean** also run separately. With SageMath’s Python as the default Python 3 interpreter, only the Lean path may need setting. To rebuild the preprint run **tectonic orbit.tex** with the five included TeX fragments alongside it.

[Coverage.lean](Coverage.lean) checks primary polynomial zeros, lifts and supplementary determinants. [Minors.lean](Minors.lean) checks the selected binary inverses and a conditional dimension calculation. [Lattice.lean](Lattice.lean) checks the change of Gram matrix, the index deduction and two arithmetic consequences of parity. Of the eleven statements, six have no axiom dependencies. The others use a subset of propext, Classical.choice and Quot.sound. See the [coverage](results/lean.log), [matrix](results/minors.log) and [lattice](results/lattice.log) audits. The arithmetic geometry, descent inputs and local arguments rely on the written proof and the numerical verifiers. The full theorems have not been formalized in Lean.

The construction uses [Dujella, Kazalicki, Mikić and Szikszai](https://arxiv.org/abs/1507.00569). The higher bounds use [Fisher, Theorem 2.1 and Lemma 2.2](https://arxiv.org/pdf/1509.03234#page=4). The height calculation uses [Schütt and Shioda, §11.8](https://arxiv.org/pdf/0907.0298#page=51). AI tools assisted with the arguments, code, independent checks and exposition. There has been no external referee review.

<a id="ru"></a>
## По-русски

Критерий для $V_{13}$ переносится на всё семейство $V_h$ при нечётных $|h|\ge3$. Если существует седьмое число, ранг всех 18 вспомогательных кривых при данном индексе должен вырасти как минимум до четырёх. Кривые разбиваются на девять пар с равными рангами. Достаточно доказать ранг три у одной кривой, чтобы исключить семёрку при этом индексе.

В общем слое ранг каждой из шести моделей равен трём. Для отдельных значений параметра он может вырасти. В §12 дано правило выбора кривой по остатку от деления индекса на 12. Оно указывает, где спуск по степеням двойки допускает верхнюю границу три. Пока не доказано, что хотя бы одна из девяти пар даёт ранг три при каждом индексе. Общая задача о рациональной диофантовой семёрке остаётся открытой в этой работе.
