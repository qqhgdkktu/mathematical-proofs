# Sparse directions and local obstructions for the order-three product problem

**Mikita Aharodni · 1 January 2027 · Research preprint**

[PDF](order-three-directions.pdf) · [Manuscript](order-three-directions.md) · [TeX](order-three-directions.tex) · [Author’s page](https://mikitaaharodni.com/papers/diophantine-septuple/2027-01-01/order-three-directions.html) · [rStation 319 v1](https://rstation.ai/problems/diophantine_septuple/papers/319/v1)

We count reduced directions for rational Diophantine triples of order three that could admit the negative product. Their density is zero. All 60,795,197 directions through height 20,000 are excluded for every rational scale. Two curves of genera 33 and 129 have points over every completion and no rational points. For a different projection the lower genus bound for pointed double covers rises to 1827. The bound 1874 is conditional. The rational septuple problem remains open.

A direction is the reduced ratio of the two smaller absolute reciprocal pair roots. Its height is the sum of its numerator and denominator. The upper estimate is $O_\varepsilon(H^2(\log H)^{-3/4+\varepsilon})$. The lower bound in §4 concerns local solubility only. In a family carrying the roots, a nonconstant direction has even degree at least four. Section 7 assumes a map of degree two in A and a rational point in the prescribed real chart.

## What changed after [paper 315](https://rstation.ai/problems/diophantine_septuple/papers/315/v1)?

The last genus-1755 representative was (2,17). In [§7](order-three-directions.md#7-the-other-projection-and-a-class-number-certificate) a degree-40 field has ordinary class number one. Local division then determines the rational points of the auxiliary curve of genus 19. None lies over a finite value with |A| > 3.

| Sections | Result | Where to check |
| --- | --- | --- |
| (2,17) | Excluded unconditionally | Appendix C, README and application §§1–5 |
| (7,±16) | Both signs excluded unconditionally | Appendix S, §§8–9 |
| (4,±17) | Conditional on odd class numbers for the two indicated degree-34 fields | Appendix S, §§8–9 |

The bound 1827 assumes a degree-two function A, four nonzero squares in the function field and a rational point with A > 3 and 1 < b < (A − 2)². The direction count in §§2–5 does not require this parametrization. It allows exceptional directions above height 20,000.

## Files and checks

Check all files with `shasum -a 256 -c SHA256SUMS`. Extract the archives separately.

- [Compact supplement](supplement.zip) contains the full direction verifier and both technical appendices except three large tables in C. From the extracted directory run `sh checks/verify.sh` with C++17, Python 3.13 and cypari2 2.2.9 using PARI 2.17.4. Compare with checks/expected.log.
- [Russian notes, HTML reader and direction certificates](all-triples-2027-01-01.zip) include an offline index.html and the same direction tests.
- [Complete appendix C](class40-2027-01-01.zip) contains all tables for the unconditional step from 1755 to 1827. Read README.md and application.md together.
- [Complete appendix S](section1755-2027-01-01.zip) gives the two further signed exclusions and the conditional step to 1874. Appendix C resolves the earlier degree-forty hypothesis in S. The separate order-four calculation in diagonals.md records [the public discussion](https://rstation.ai/r/diophantine_septuple/posts/341#comment-86LB1z9Lp7kR3FPD) and its sources. No joint authorship is implied.

Run `sh verify.sh core` inside each complete appendix with the SageMath 10.10 Python environment, SymPy, NumPy and PARI development files. The [release transcript](checks.log) records both core replays and the full direction check in that order. Core mode reuses stored counts and section data. To regenerate those use `sh verify.sh full` in each appendix, sequentially. The large prime count requires about 130 MB of temporary disk space.

OpenAI Codex assisted with the mathematical development, writing, computation and internal checks. The manuscript is a partial result. No external expert review or Lean formalization is claimed.

## Reading notes for [rStation 319 v1](https://rstation.ai/problems/diophantine_septuple/papers/319/v1)

In Theorem 1, $L_0(H)$ counts each direction once if at least one assignment works at every place. At height 20,000 the sieve leaves 5,799 labels on 5,783 directions. Of these, 24 labels fail modulo 256. The remaining 5,775 labels represent 5,759 directions. The global checks exclude them all.

For reference, the two estimates in [§3](order-three-directions.md#3-counting-directions) can be cited here as Lemma 3.1, “Character averages”, and Lemma 3.2, “Lattice sieve”. The headings in v1 are unnumbered.

[Stoll's work](https://arxiv.org/abs/1711.00500) studies diagonal genus-five curves for extending quadruples and specialization over the rational function field. [rStation 28 v2](https://rstation.ai/problems/diophantine_septuple/papers/28/v2) gives a failure of the Hasse principle in genus 21 for the regular-twin construction. The examples in §4 concern the order-three product construction.

The rStation review reproduced the complete direction sieve and the endpoint test, checked the large local example and sampled twelve norm witnesses. The reviewer lacked SageMath and cypari2/PARI. The rank, torsion, class number and local Jacobian runs in the release transcript are the author's computational checks.
