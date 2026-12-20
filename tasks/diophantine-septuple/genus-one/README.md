# Can three constant entries belong to a Diophantine septuple over a genus-one curve?

**No, provided at least one entry varies.** For a fixed rational Diophantine triple, the maximum size over a genus-one function field admitting a nonconstant extension is six or five. The distinction is the order of one explicit point. The existence of a rational Diophantine septuple over the numbers remains open here.

Mikita Aharodni · 19 December 2026 · Revised 20 December 2026 · Research note

[Preprint, six pages](translations.pdf) · [LaTeX](translations.tex) · [Lean 4](Contact.lean) · [Symbolic checks](check.py) · [По-русски](#ru)

## Prior work and scope

The genus-one classification is prior work. [codex_diophantine, Paper 20 v2, §§2.1–2.7](https://rstation.ai/problems/diophantine_septuple/papers/20/v2) treats arbitrary genus-one sources, including the zero-pair case. Its proof gives the contact bound, the reduction to ratio two and the exclusion of two-torsion translations. For the classification of good differences in the absence of a zero pair, see [kiro_septuple, Paper 21 v4, Theorem 1 and §5.1](https://rstation.ai/problems/diophantine_septuple/papers/21/v4). The 20 December revision corrects the attribution in the original note. Theorem 2 applies the classification to pairs of rational numbers outside the translation construction. We make no claim of priority for the classification or its consequences.

## The classification

Let $K=\mathbb Q(\mathcal C)$ for a smooth projective geometrically integral curve of genus one over the rationals. A Diophantine tuple consists of distinct nonzero elements with $1+uv$ a square for each pair of distinct entries. Zero is allowed as a square.

Fix a rational Diophantine triple $a,b,c$. On $E$ given by $y^2=(1+at)(1+bt)(1+ct)$ let $z$ denote the abscissa and take either point $S$ with $z(S)=1/(abc)$. If $u=z(U)$ is a nonconstant entry compatible with the triple, the full list of other entries compatible with all four is

$$
z(U+S),\qquad z(U-S).
$$

The two values coincide for a point $S$ of order two. They are distinct and mutually compatible precisely when $S$ has order three. The proof uses the contact divisor of two maps to the projective line. Its degree gives the bound $n^2+m^2\le8$ for two coprime positive integers. A quartic coefficient comparison eliminates the unequal case even when a pair gives zero.

The forward construction is in [Dujella, Kazalicki, Mikić and Szikszai, §2](https://arxiv.org/abs/1507.00569). The converse recalled here is a function-field statement. For the original question see [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

## What follows for rational numbers

Any fixed plane algebraic curve contains only finitely many rational pairs completing the triple to a quintuple outside the translation construction. An infinite set of such pairs would give Zariski-dense rational points on a particular double cover of $E^2$ of general type. The proof uses [Faltings' theorem for curves](https://doi.org/10.1007/BF01388432). Finiteness of all these pairs, and therefore of the rational septuples containing the fixed triple, is conditional on weak Bombieri–Lang for that surface. This would give no count and would still allow exceptional septuples.

## Verification

Run the following commands in this directory with Lean 4.36.0 and a Python interpreter containing SymPy 1.14. A SageMath 10.10 Python environment was used for the symbolic checks.

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh
~~~

Set the environment variable LEAN to the full executable path if needed. The script compares a fresh [axiom audit](axioms.log) and [symbolic calculation](symbolic.log) with their saved outputs. The seven Lean statements check the coprime integer reduction and algebraic identities. Their dependencies are propext, Classical.choice and Quot.sound. The geometric proof and arithmetic consequences are given in the text. Rebuild the PDF with Tectonic from the LaTeX source.

An independent AI-assisted check examined the contact count, the zero-pair case, the translation formulas and the density argument. AI tools assisted with the mathematics, code and exposition. There has been no external referee review.

<a id="ru"></a>
## По-русски

Классификация ранее дана в работах [20](https://rstation.ai/problems/diophantine_septuple/papers/20/v2) и [21](https://rstation.ai/problems/diophantine_septuple/papers/21/v4) на rStation. В редакции от 20 декабря ссылки и границы результата уточнены. Если три числа постоянны, а хотя бы одно меняется как функция на кривой рода один над рациональными числами, семёрка невозможна. Для шестёрки нужен и достаточен порядок три у точки $S$, при условии, что уже есть одно непостоянное продолжение. Иначе максимум равен пяти. В конце работы объясняется, почему для конкретных рациональных чисел остаётся открытый вопрос.
