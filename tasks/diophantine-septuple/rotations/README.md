# Gaussian rotations and a local-global obstruction for rational Diophantine tuples

**Mikita Aharodni · 29 December 2026 · Research preprint**

[Read the paper](rotations.pdf) · [LaTeX source](rotations.tex) · [Check the triangle](global/triangle.py) · [Checksums](SHA256SUMS) · [По-русски](#по-русски)

The [rational Diophantine septuple question](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) remains open. Entries can have either sign and zero is allowed as a pairwise square.

## Results

- **A local-global obstruction.** Prescribe the classes of 1 + x² and 1 + y² modulo fourth powers to be 457 and 3490. There are solutions with 1 + xy square over every completion, with the same Gaussian labels. Each edge separately has a rational solution. No rational pair works. [The proof](triangle.tex) uses descent on three elliptic curves and incompatible reductions modulo 7.
- **Arbitrary norm classes.** [The rotation formulation](framework.tex) specifies a coset modulo doubling on each edge. [The square-class argument](classes.tex) constructs systems of any size that pass the local and reciprocity tests. For seven nontrivial square classes a prime at least 53 must divide one class. The bound rises to 61 for distinct classes and 73 for independent classes.
- **Every hypothetical septuple** has some entry x and a prime p ≥ 29 with the valuation of 1 + x² outside 4ℤ. This includes negative valuations. [Proof](support.tex) · [116 lists](global/pre23.txt) · [Elliptic data](global/cert23.json) · [Results](global/final23.log)
- **A sufficient construction.** Let S be the positive rationals r with (1 + r²)/2 a rational square. If u, v, w, uv, uw, vw and uvw all belong to S and differ from 1, at least one of their squarefree representatives exceeds 4,000,000. [The proof](cube.tex) covers 625,755 planes of square classes, without bounding the heights of the rationals. A [separate search](search.tex) excludes 406,400,000 pairs of indices in a specified family. The search gives no bound outside that family.

## Reproduction

Run from the root of this directory. The elementary triangle test uses only Python. The full enumeration and the separate search also use a C++17 compiler with 128-bit integer support. The scripts use temporary directories. Leave assertions on. The recorded outputs were produced on macOS with CPython 3.14 and Apple Clang. Use CPython 3.10 or later. Exact output comparisons may depend on the ordering of sets and counters in the interpreter.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B global/triangle.py
sh replay.sh
sh replay.sh full
sh anchors.sh
```

The triangle check finds 67 odd-prime witnesses, upper bounds 4 and 2 for the two descent images on each curve, and forced real parts 4, 0, 1 modulo 7. The estimate for the remaining primes is in Section 3. The short replay checks the supplied certificates, examples and final exclusions. Full mode includes it and regenerates the enumerations in Sections 4, 5 and 8. Allow several minutes on a recent laptop. The separate search ends with 48 exact points, 435 comparisons and no survivors by round 22.

| Files | Role |
| --- | --- |
| [local](local/) | Two enumerations of 4,078 locally compatible lists using primes through 61 |
| [global](global/) | Reciprocity, the three-curve example and the support computation on 31 curves. The 116 rows successively reduce to 27, 15, 12, 11, 2, 1 and 0 |
| [cube](cube/) | Five disjoint intervals, 1,208 planes after individual tests and 26 after the first joint tests. The point and tangent checks include 21 auxiliary test configurations |
| [last](last/) | The two remaining cases in the third interval. The last case in the fifth interval is in [four.py](cube/four.py) and the written proof |
| [anchors.sh](anchors.sh) | Separate bounded search and rational-arithmetic cross-check |

Optional independent checks use Lean 4.36.0 and SageMath 10.10. Set `SAGE_PYTHON` to an interpreter with SageMath available and put the Sage environment on PATH. The LaTeX entry point reads the adjacent chapter files.

```sh
lean Rotations.lean | cmp - lean-axioms.log
"$SAGE_PYTHON" -B crosscheck.py | cmp - crosscheck.log
(cd global && "$SAGE_PYTHON" -B sage23.py | cmp - sage23.log)
(cd last && "$SAGE_PYTHON" -B sage_check.py | cmp - sage_check.log)
tectonic rotations.tex
```

The optional SageMath calculations check the reductions for selected lists, the matrix identity at small primes, all 116 lists at the seven final primes, and the two cases in the third interval. Regenerating the PDF can change its binary checksum.

## Scope of verification

[Lean](Rotations.lean) checks ten polynomial identities, using only the standard axioms listed in [the axiom report](lean-axioms.log). The local arguments, global descents and enumeration are outside that formalization. OpenAI Codex assisted with the mathematics, writing, programs and internal audits. There has been no external peer review.

The [references](references.tex) include [circular coordinates](https://arxiv.org/abs/2101.11705), [isotropic classes](https://rstation.ai/problems/diophantine_septuple/papers/85/v2), [the slope parametrization](https://rstation.ai/problems/diophantine_septuple/papers/192/v1) and [Tunnell's criterion](https://doi.org/10.1007/BF01389327). All programs and supplied computational data were prepared for this research. No separate software or data licence is granted with this release.

## По-русски

[Препринт](rotations.pdf) посвящён совместимости поворотов. При классах 457 и 3490 по модулю четвёртых степеней совместное решение есть во всех пополнениях, каждое ребро отдельно решается над рациональными числами. Собрать рациональную пару невозможно. Это следует из противоречия по модулю 7.

Для любой гипотетической семёрки найдётся простое p ≥ 29, для которого хотя бы одна из оценок 1 + x² не делится на четыре. Для отдельной конструкции из четырёх дробей один из семи бесквадратных представителей обязан превышать 4 000 000. Общая задача остаётся открытой.
