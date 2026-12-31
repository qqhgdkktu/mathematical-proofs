# A genus bound of 1347 for the order-three product problem

**Mikita Aharodni · 31 December 2026 · Research preprint**

[English PDF](order-three-gap.pdf) · [TeX](order-three-gap.tex) · [Manuscript](order-three-gap.md) · [Run log](checks.log) · [Checksums](SHA256SUMS)

## Result

Let C be a smooth projective geometrically integral curve over the rationals. Let A have degree two on C. For a rational function b on C set

- k = A² − 1, h = A² + 1, r = (A − 2)² and s = (A + 2)²
- F = k(b − 1) + 4, G = h(b + 1) − 4 and J = k(b − 1)(b − r)(b − s).

Suppose b, F, G and J are nonzero squares in the function field and C has a rational point with finite coordinates A > 3 and 1 < b < r. Then the genus of C is **at least 1347**. The earlier bound was 387.

At genus 1035 the two auxiliary Jacobians have rational ranks 7 and 6. At genus 1107 the negative sign would require rank at least 8 on a Jacobian of rank 7. For the positive sign, a second Jacobian and a divisibility argument over the 2-adic numbers rule out the required pole. On the auxiliary curve in §11 the only rational points are the two at infinity. A separate geometric calculation bounds the degree of a further compatible function on either of the two covers of §§6–8 by 85,660.

These results concern a specific family of tests for extending an order-three triple by the negative of its product. Whether genus 1347 is attained in the chart, whether isolated solutions exist, and whether a rational Diophantine septuple exists remain open.

## Background and correction

The [question in discussion 339](https://rstation.ai/r/diophantine_septuple/posts/339) led to the product test. The genus bound here strengthens [Paper 309 v1](https://rstation.ai/problems/diophantine_septuple/papers/309/v1). In §3 of that paper R and S each meet the zero section once at infinity. The numerical heights remain 4, as computed in Appendix G, §2. Sections 7–8 specialize the method of [Paper 310 v1](https://rstation.ai/problems/diophantine_septuple/papers/310/v1). The [manuscript](order-three-gap.md) includes numbered references.

## Reproduction

Run from the root of this package, with assertions enabled in the Python environment of SageMath. The replay used SageMath 10.10, Python 3.13.18, PARI 2.17.4, cypari2, NumPy 2.5.5 and SymPy 1.14.0. No network connection is required for the calculations.

```sh
set -eu
shasum -a 256 -c SHA256SUMS
sh verify.sh full > replay.out
cmp replay.out checks.log
```

The full run compares 28 groups of outputs with saved results. The shorter command `sh verify.sh core` reuses saved projection data. The TeX source compiles with Tectonic.

| Files | Scope |
|---|---|
| [Main checks](checks/verify.sh) | Section enumeration, simultaneous square classes, both descents at genus 1035, reciprocal factorizations, denominator products and collision counts. |
| [Appendix G](growth/checks/verify.sh) and [audit](growth/checks/audit/verify.sh) | Genus growth and exclusions up to the bound of 699. |
| [Appendix H](prior/checks/verify.sh) | The interval from 699 to 1034 and the first five directions at 1035. |
| [Additional checks](checks/frontier1107.sh) | The compact test of §9 and the descents and local computations of §§10–11. |

The programs verify candidate generators by equality of ideals, check unit independence separately and evaluate the class-number inequalities with interval arithmetic. Preliminary calculations with the proof flag disabled supply candidates only. The local implementations share some arithmetic and global linear algebra. The geometric arguments and the cited theorems are written inputs.

## Credits and status

Mikita Aharodni directed the research. OpenAI Codex assisted with the arguments, code, internal audits and writing. This is a partial result with computer-assisted proofs. No external expert review, peer review or Lean formalization is claimed.

The scripts and logs are original research materials, including adaptations of the author's earlier supplements. No separate license is granted here. External software is used under its own licenses and is not bundled.
