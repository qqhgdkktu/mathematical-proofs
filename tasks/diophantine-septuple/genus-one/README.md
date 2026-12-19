# Can three constant entries belong to a Diophantine septuple over a genus-one curve?

**No, provided at least one entry varies.** For a fixed rational Diophantine triple, the maximum size over a genus-one function field admitting a nonconstant extension is six or five. The distinction is the order of one explicit point. The existence of a rational Diophantine septuple over the numbers remains open here.

Mikita Aharodni · 19 December 2026 · Research preprint for technical review

[Preprint, six pages](translations.pdf) · [LaTeX](translations.tex) · [Lean 4](Contact.lean) · [Symbolic checks](check.py) · [По-русски](#ru)

## The theorem

Let $K=\mathbb Q(\mathcal C)$ for a smooth projective geometrically integral curve of genus one over the rationals. A Diophantine tuple consists of distinct nonzero elements with $1+uv$ a square for each pair of distinct entries. Zero is allowed as a square.

Fix a rational Diophantine triple $a,b,c$. On $E$ given by $y^2=(1+at)(1+bt)(1+ct)$ let $z$ denote the abscissa and take either point $S$ with $z(S)=1/(abc)$. If $u=z(U)$ is a nonconstant entry compatible with the triple, the full list of other entries compatible with all four is

$$
z(U+S),\qquad z(U-S).
$$

The two values coincide for a point $S$ of order two. They are distinct and mutually compatible precisely when $S$ has order three. The proof uses the contact divisor of two maps to the projective line. Its degree gives the bound $n^2+m^2\le8$ for two coprime positive integers. A quartic coefficient comparison eliminates the unequal case even when a pair gives zero.

The forward construction is in [Dujella, Kazalicki, Mikić and Szikszai, §2](https://arxiv.org/abs/1507.00569). The converse in this note is a function-field statement. For the original question see [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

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

Если три числа постоянны, а хотя бы одно меняется как функция на кривой рода один над рациональными числами, семёрка невозможна. Для шестёрки нужен и достаточен порядок три у точки $S$, при условии, что уже есть одно непостоянное продолжение. Иначе максимум равен пяти. На последней странице объясняется, почему для конкретных рациональных чисел остаётся открытый вопрос.
