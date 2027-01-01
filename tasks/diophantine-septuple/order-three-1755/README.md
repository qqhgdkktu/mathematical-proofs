# A genus-seven obstruction and a genus bound of 1755 for the order-three product problem

**Mikita Aharodni · 1 January 2027 · Research preprint**

[English PDF](order-three-1755.pdf) · [Manuscript](order-three-1755.md) · [TeX](order-three-1755.tex) · [Abstract](metadata.json) · [Appendices and code](supplement.zip) · [Replay](checks.log) · [Checksums](SHA256SUMS) · [rStation 315 v1](https://rstation.ai/problems/diophantine_septuple/papers/315/v1)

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

## Reading guide to rStation 315 v1

The labels A–E refer to the directories in the table above. This guide accompanies the original manuscript and supplement. An open case at an earlier stage is superseded when its row below gives an exclusion. A pair with ± denotes both representatives with the positive case first. Simultaneous negation and interchange are accounted for in §2.

| Sections | Genus | Obstruction or status | Proof |
|---|---:|---|---|
| (9,±12) | 1347 | Degree-24 factors, pole at 3 and classes of X ± Y | A, «Одинаковые многочлены», [313](https://rstation.ai/problems/diophantine_septuple/papers/313/v1) §§6, 10–11 |
| (2,±15) | 1371 | Pole at 7 or 5 on the two auxiliary curves | B §2, 313 Appendix H §§4–8 |
| (8,13) | 1395 | Only infinities on the twist by 5 | B §2, 313 §11 |
| (8,−13) | 1395 | Required rank 8 exceeds upper bound 7 | B §2, 313 §§6, 10 |
| (4,±15) | 1443 | Pole at 7 or 5 as for (2,±15) | B §2, 313 Appendix H §§4–8 |
| (7,±14) | 1467 | Degree-28 forms with constants 7 and −9 for +, 242369 for − | C §§2–9 |
| (1,±16) | 1538 | Square condition on L(A + 1) | C §9 |
| (6,±15) | 1563 | Same degree-28 obstructions as (7,±14) | C §§2–9 |
| (11,±12) | 1586 | Earlier section exclusion | C §2, [309](https://rstation.ai/problems/diophantine_septuple/papers/309/v1) Theorem 2 |
| (3,±16) | 1587 | The factor g₂ for each sign | C §§9–10 |
| (10,13), (9,14) | 1611, 1659 | Fermat’s square-area descent | D §§2–3 |
| (10,−13), (9,−14) | 1611, 1659 | Only infinities on the genus-17 curve | D §§4–9 |
| (5,±16) | 1683 | Fourth powers | D §10 |
| (0,17) | 1725 | Uniform octic tests or the full sieve and 309 Theorem 3 | E §§2–7, 10 |
| (8,±15) | 1731 | Two decics with only the points at infinity | E §§7–9 |
| (2,−17) | 1755 | Three squares with nonzero square difference | E §10 |
| (2,17) | 1755 | Open. A solution forces a pole at 47 and ranks ≥ 8 and ≥ 7 | E §11 |

**Rank count in §4.** All dimensions are over the field with two elements. On the rational Jacobian modulo doubles, rank equals dim im δ + dim ker δ − dim B(ℚ)[2]. The global image has dimension one after removing scalars. The kernel has dimension one by [5, Theorem 11.3] in the paper. One rational two-torsion dimension leaves rank 1 + 1 − 1 = 1.

At 2 the four even orbits modulo complement contribute three two-torsion dimensions. Scalar injectivity rules out a further exchange character. The formal group contributes seven dimensions from the dimension of the Jacobian. The descent kernel removes one dimension. Restoring the three independent scalar classes gives 3 + 7 − 1 + 3 = 12.

Reference [1] appeared as [There Are Infinitely Many Rational Diophantine Sextuples](https://doi.org/10.1093/imrn/rnv376), *International Mathematics Research Notices* 2017(2), 490–508. The rStation report describes selected independent arithmetic checks. Its reviewer did not run the SageMath computations.
