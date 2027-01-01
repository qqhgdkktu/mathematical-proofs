# A genus-seven obstruction and a genus bound of 1755 for the order-three product problem

**Mikita Aharodni · 1 January 2027 · Research preprint**

[English PDF](order-three-1755.pdf) · [Manuscript](order-three-1755.md) · [TeX](order-three-1755.tex) · [Abstract](metadata.json) · [Appendices and code](supplement.zip) · [Replay](checks.log) · [Checksums](SHA256SUMS)

## Result

Let C be a smooth projective geometrically integral curve over the rationals, A a function of degree two and b a rational function on C. Put k = A² − 1, h = A² + 1, r = (A − 2)² and s = (A + 2)².

Suppose that b, k(b − 1) + 4, h(b + 1) − 4 and k(b − 1)(b − r)(b − s) are nonzero squares in the function field. If C has a rational point with finite A > 3 and 1 < b < r, its genus is **at least 1755**. The previous bound was [1347](https://rstation.ai/problems/diophantine_septuple/papers/313/v1).

Theorem 2 excludes an infinite series including (0,17). Theorem 3 determines the two rational points on an auxiliary genus-seven curve. Theorem 4 treats both signs of (8,±15). Section 7 excludes (2,−17) by descent and shows that a point for (2,17) would force a denominator divisible by 47 and ranks of at least eight and seven on two genus-nineteen Jacobians.

**Still open** — the remaining representative (2,17), attainment of genus 1755 in this chart, isolated solutions and the general rational septuple problem.

## Reproduction

Use SageMath 10.10 with its Python on PATH, SymPy, NumPy and PARI. Enable assertions. From the directory containing this file run

```sh
shasum -a 256 -c SHA256SUMS
unzip -q supplement.zip -d proof
cd proof/case1725-2027-01-01
sh verify.sh full
```

The expected transcript is [checks.log](checks.log). The short command `sh verify.sh core` reuses saved calculations. Full mode reconstructs the last interval, compares the two local computations for each representative and checks the pole and tangent calculations at 47. Both local implementations share linear algebra. The earlier stages have their own proofs and commands. Run each from its directory with all sibling directories intact.

| Appendix | Directory in the ZIP | Bound | Replay |
|---|---|---:|---|
| A | after-313-2026-12-31 | 1371 | `sh verify.sh` |
| B | section1371-2026-12-31 | 1467 | `sh verify.sh full` |
| C | poles-2027-01-01 | 1611 | `sh verify.sh full` |
| D | case1611-2027-01-01 | 1725 | `sh verify.sh full` |
| E | case1725-2027-01-01 | 1755 | `sh verify.sh full` |

The Russian proofs are in the five README files. The input paper and its checks are in `order-three-gap-2026-12-31`. Each earlier statement records the unresolved cases at that stage. Appendix E §12 separately assesses the applicability of the arithmetic tensor curve work. The proof uses no conjectural rank bound from that work.

Mikita Aharodni directed the research. OpenAI Codex assisted with the mathematics, writing, computations and internal checks. The replay covers finite arithmetic in Appendix E. The mathematical arguments require review. No external peer review or Lean formalization is claimed.
