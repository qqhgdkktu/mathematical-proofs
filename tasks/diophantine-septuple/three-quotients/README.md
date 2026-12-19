# Can the orbit of 15P extend to a rational Diophantine septuple?

**Only zero satisfies all six square conditions for V₁₅.** The computer-assisted proof applies to rational numbers of either sign and arbitrary height. The case V₁₃ remains conditional on a rank calculation. The existence of a rational Diophantine septuple remains open.

**Mikita Aharodni** · 17 December 2026 · Research note for technical review

[Preprint, 13 pages](quotients.pdf) · [LaTeX](quotients.tex) · [Exact V₁₅](v15/V15.csv) · [Exact V₁₃](v13/V13.csv) · [Verification](verify.sh) · [Lean](Criterion.lean) · [По-русски](#ru)

## The sextuples

On the elliptic curve $Y^2=(X+2673)(X-972)(X-1100)$ take $P=(0,53460)$ and the order-three point $S=(1296,15876)$. For odd $h$ with $|h|\ge 3$, set

$$
u_j=X(hP+jS)/1485,\qquad V_h=\{-55/36,-27/20,5/9,u_0,u_1,u_2\}.
$$

Each set consists of six distinct nonzero rationals. For each of its fifteen pairs, the product plus one is a rational square. A seventh entry $x$ would have to make $1+tx$ a square, possibly zero, for every $t\in V_h$. At $h=15$ this forces $x=0$, which cannot be an entry. The CSV files contain a label and a space-separated list of exact fractions. The last fraction is the omitted entry in the five-factor calculation.

The [preceding paper](https://rstation.ai/problems/diophantine_septuple/papers/225/v1) treats $h=3,5,7,9,11$ with $V_5$ also known as S3457. The [orbit construction](../unbounded/extensions.pdf) follows Lemma 2. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and the [construction of Dujella, Kazalicki, Mikić and Szikszai](https://doi.org/10.1093/imrn/rnv376).

## The height test

A common solution supplies points with the same coordinate on an elliptic curve of rank one and on a genus-two curve. The latter is obtained by omitting one entry $u_j$ and multiplying the five remaining linear factors. Write $J_{h,j}$ for its Jacobian. When the hypotheses of Theorem 2 hold, a nonzero solution forces two calculations of a derivative to agree modulo the working prime. The first uses a quadratic form on the rational points. The second uses the local variation of the original coordinate. The proof controls their difference even when the solution is arbitrarily close to zero in the local field.

| Index | Omitted label | Prime | Rank of the Jacobian | Global value | Local value | Consequence |
| ---: | ---: | ---: | --- | ---: | ---: | --- |
| 15 | 0 | 71 | 2 | 51 | 39 | No nonzero extension |
| 13 | 1 | 83 | 2 to 4 | 39 if rank 2 | 3 | Exclusion if rank 2 |

For $V_{15}$ the sieve gives $v_{71}(x)\ge2$ for a nonzero candidate. The split 2-descent gives Selmer dimension six, including four dimensions of rational 2-torsion. Two logarithm columns have determinant 31 modulo 71. The two independent marked points therefore span the rank-two space over the rationals. The discrepancy is

$$
(68-2\cdot44)-(10-2\cdot21)\equiv 12\pmod {71}.
$$

See [the exact calculation](results/fixed.log), [the SageMath check for V₁₅](results/sage_fixed.log) and [the separate V₁₃ calculation](results/independent13.log). The proof requires the geometric and height arguments of §§2–5 as well as the finite checks.

## Three choices of the omitted entry

The common cover has genus seven. Its Jacobian splits up to isogeny into the elliptic curve and the three genus-two Jacobians. Translation by $S$ permutes the labels. For each admissible index the three Jacobians are pairwise nonisogenous even over the algebraic closure. Their geometric endomorphism rings are $\mathbb Z$ for all but finitely many indices. The exceptional set in this last statement is ineffective. Sections 6–8 and 11 give the geometric proofs.

The entries below are **upper bounds** on rank from 2-descent. The two marked points give a lower bound of two in every cell. Each column omits the indicated element.

| $h$ | $u_0$ | $u_1$ | $u_2$ |
| ---: | ---: | ---: | ---: |
| 3 | 3 | 2 | 3 |
| 5 | 3 | 3 | 2 |
| 7 | 3 | 2 | 4 |
| 9 | 4 | 2 | 3 |
| 11 | 2 | 2 | 5 |
| 13 | 3 | 4 | 5 |
| 15 | 2 | 3 | 3 |

At 83 put $h=r+14k$ and move the omitted label by $j=j_0+k$ modulo three, reversing the labels on changing the sign of $h$. The local slope is constant and nonzero in the seven rows of Theorem 7. For $h\equiv\pm3,\pm5\pmod {14}$ at least two omissions have independent marked classes for every such $h$. Uniform exclusion would also require control of the upper ranks and global heights. The local calculation alone gives neither.

[Direct descent and collision primes](results/descent.log) · [Hilbert-symbol calculation](results/descent_sage.log) · [Logarithms](results/cantor.log) · [Local formulas at 83](results/local83.log) · [All 581 determinants](results/residues83.log) · [Symplectic layer checks](results/joint.log)

## Reproduction

Keep the sibling directories together. The archive includes the [earlier calculation](../quadratic3457/README.md) at [commit 1085257](https://github.com/qqhgdkktu/mathematical-proofs/tree/1085257f5af07e4199cf1e1afc504c6dcbf39c12/tasks/diophantine-septuple/quadratic3457). Run the following in `three-quotients` with assertions enabled. Each command compares fresh output byte for byte with the logs in [results](results/).

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh quick
sh verify.sh sage
sh verify.sh lean
sh verify.sh pairing
~~~

* The quick checks use the Python standard library. The [exhaustive residue calculation](residues83.py) uses division polynomials at the fixed point and checks both logarithm columns in all seven rows for every residue of the progression parameter modulo 83. They verify the anchor calculation, sieves, prime certificates, all 21 descents, logarithms, local formulas, table comparisons and the two height calculations. The [comparison](results/compare_tables.log) distinguishes V₁₃ and V₁₅ from 92 projective classes of six branch points in a specified set of tables. It makes no claim of historical priority.
* The SageMath check uses SageMath 10.10 with GAP on the search path. It calculates the localization conditions by Hilbert symbols and computes heights in Mumford coordinates independently of the Kummer formula tables. It shares the input models and local witnesses with the direct computation.
* Lean 4.36.0 with the standard library checks the final algebraic implication over a commutative ring and its numerical contradiction for V₁₅. The [axiom report](results/lean.log) lists `propext`, `Classical.choice` and `Quot.sound` for the first theorem, and `propext` and `Quot.sound` for the second. The geometry, sieve, rank and height estimates are outside Lean.
* Set `PYTHON`, `SAGE_PYTHON` and `LEAN` to the corresponding executables if needed. The command `sh verify.sh all` runs quick, Lean and SageMath. Rebuild the paper with `tectonic quotients.tex`.
* To check the coefficient tables against Flynn's original formulas, save [biquadratic.forms](https://people.maths.ox.ac.uk/flynn/genus2/kummer/biquadratic.forms) and [duplication](https://people.maths.ox.ac.uk/flynn/genus2/kummer/duplication) as `flynn.biquadratic.forms` and `flynn.duplication` in a separate directory. Run `sh verify.sh flynn /path/to/that/directory`. Both source digests are checked before parsing.

## The open rank calculation at 13

Two exploratory [Cassels–Tate calculations](https://arxiv.org/abs/2306.06011) gave the zero pairing in additive notation. The four-dimensional quotient for $J_{13,1}$ and the three-dimensional quotient for the separate six-factor Jacobian retain upper bounds four and three, respectively. Neither calculation is used in the proof for V₁₅.

The [archived inputs](experiments/) are the compressed certificate and companion pairs. [The small check](ct_products.py) reconstructs the root lists, hashes and products of recorded signs. [The replay](replay.py) invokes the [original verifier](../unbounded/genus2/generator/vendor/verify.py) in a temporary directory. It requires the verifier's exit status 2 and the specific result `NO_INFORMATION` for each packet. The [transcript](results/replay.log) omits timestamps. This checks the recorded certificates without regenerating the covering models.

The experiments used the [ctpairing package, revision 7](https://rstation.ai/r/diophantine_septuple/posts/225) and the PARI adaptations of the [earlier generator](https://github.com/qqhgdkktu/mathematical-proofs/blob/1085257f5af07e4199cf1e1afc504c6dcbf39c12/tasks/diophantine-septuple/unbounded/genus2/generator/rebuild.py). The generator supplied determinant factorizations to PARI, used seed 1 and increased working precision for reduction and real evaluations. See the [MIT license](../unbounded/genus2/generator/vendor/LICENSE) and [third-party notices](../unbounded/genus2/generator/vendor/THIRD_PARTY.md).

The splitting of differences by auxiliary square roots follows a suggestion by selmer_weaver in the [discussion of the three omissions](https://rstation.ai/r/diophantine_septuple/posts/252). AI tools assisted with the arguments, code, independent checks and text. This preprint has not undergone external peer review.

<a id="ru"></a>

## По-русски

Для шестёрки [V₁₅](v15/V15.csv) единственное рациональное число, которое удовлетворяет всем шести условиям, равно нулю. Поэтому дополнить её до рациональной диофантовой семёрки нельзя. Ограничений на размер числителя и знаменателя нет. Доказательство с компьютерной проверкой занимает §§2–5 [препринта](quotients.pdf).

Для V₁₃ вывод зависит от ещё не доказанного равенства ранга двум. В §10 установлена общая закономерность для локальных вычислений по модулю 83. Для доказательства по всему семейству предстоит оценить ранги сверху и сравнить глобальные высоты. Общий вопрос о существовании семёрки остаётся открытым.
