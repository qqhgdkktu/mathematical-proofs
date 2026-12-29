# Joint rank bounds and norm obstructions for rational Diophantine tuples

Mikita Aharodni · 29 December 2026 · Research preprint in English

[Paper, 43 pages](sign-ranks.pdf) · [LaTeX source](sign-ranks.tex) · [Reproduction script](verify.py) · [Recorded results](checks.log) · [Checksums](SHA256SUMS)

The [problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) asks for seven distinct nonzero rationals with every pairwise product one less than a rational square. Zero is allowed as a square. **The existence question remains open.**

**Author’s copy.** The [public review of rStation 299 v1](https://rstation.ai/problems/diophantine_septuple/papers/299/v1) points out an omitted qualification at the end of the proof of Lemma 2.7. Every prime occurring to odd order in ABC is 1 modulo 8. The argument allows primes congruent to 7 modulo 8 at even exponents. The lemma already states the qualification. Theorem 2.1 and the computations are unchanged.

## The lower bound of 192

Let four positive rationals have product one. Require every singleton and every pair product r to differ from one and make (1 + r²)/2 a rational square. This would suffice to construct a septuple. Each of the six pair positions determines a genus-17 Jacobian. Theorem 2.1 raises the necessary lower bound for the sum of their rational Mordell–Weil ranks from [154 in Appendix C4](https://rstation.ai/problems/diophantine_septuple/papers/217/v1) to **192**. Isogenous factors in different positions count with multiplicity. There is no height cutoff. The bound does not apply to a general septuple.

The common class Δ records, at each odd prime with two positive and two negative singleton valuations, the parity of the least absolute valuation. It vanishes at the other primes. The sum column uses the rank-one partition restrictions. The relaxed sum drops both restrictions, keeping the singleton and binary rank bounds. The last column minimizes the largest of the six bounds separately.

| Position of Δ | Sum | Relaxed sum | Largest face |
| --- | ---: | ---: | ---: |
| Zero | 192 | 192 | 35 |
| Singleton class | 224 | 222 | 39 |
| Pair-product class | 224 | 222 | 40 |
| Independent of the singletons | 240 | 240 | 43 |

[The proof](rank/rank.tex) compares halves on two inverted triples of scales. [One program](rank/joint_rank.py) freely chooses three edge vectors. The [independent calculation](audit.py) chooses one binary column at a time by vertex degrees and counts elements of the resulting spans. The programs use the same mathematical reduction. The table gives lower bounds, with no assertion of attainability.

## Further results in the same paper

* [Sections 2 and 3](rank/README.md) prove that at least eleven of the twelve directed self-cubic positions have rank at least two. The [fixed-face proof](rank/face.tex) excludes the simultaneous singleton values 1081/119 and 289/23 at every height.
* [Sections 4 and 5](signs/signs.tex) give a conic test for arbitrary norm classes. Under a support condition at 7, four vertices suffice to witness an inconsistent system of signs. For (2, 61441, 55402) and (2, 3808177, 35160266) every pair of classes is rationally realizable and each triple is simultaneously realizable over every completion. Neither triple is realizable over the rationals. A family of obstructed pairs has unbounded prime support. See the [pair](signs/pairs.py) and [triple](signs/triples.py) checks.
* [Section 6](geometry/geometry.tex) gives determinant and size inequalities, including mixed signs and zero edge roots. For seven positive entries in increasing order and B the product of their reduced denominators we obtain B x₇ > 168000000000 x₁¹⁵. The [integer certificates](geometry/check.py) check the constants.
* [Section 7](cycles/cycles.tex) identifies the fibration in [rStation 120 v2, Section 6](https://rstation.ai/problems/diophantine_septuple/papers/120/v2). Its generic rank is three and its torsion group is cyclic of order four. The sections generate a subgroup of index prime to six modulo torsion. We do not determine the exact index. The two finite searches found no extension in the tested sets.

## Reproduction

From this directory use Python 3.10 or later with assertions enabled. The first replay uses the standard library. The second also runs the symbolic identities with SymPy. To rebuild the PDF, run Tectonic in a separate copy or use its output directory option.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B verify.py --symbolic
tectonic -X compile sign-ranks.tex
```

The standard checks ran under Python 3.14.2. The [full short replay](checks.log) used Python 3.13.18 and SymPy 1.14.0. The PDF was compiled with Tectonic 0.17.0. The [bibliography](references.tex) identifies the versioned inputs to the proofs. No private inputs are needed.

For the longer searches follow [cycles/README.md](cycles/README.md) using gmpy2, C++17 and GMP. The [search record](cycles/search.log) includes the data hashes, 6,085,998 completion trials on 69,954 sextuples, 1,346,035,197 graph comparisons and three exact graph controls. The data are regenerated from the included programs. These counts measure finite experiments only.

Mikita Aharodni directed the research. OpenAI Codex assisted with the arguments, code, writing and checks. The review was AI-assisted. The preprint has no external peer review or Lean formalization.
