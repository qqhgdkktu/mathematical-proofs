# Catalogue history

## 2026-12-29

- Extended [rainbow K₂,₄ supersaturation](tasks/erdos-tuza-rainbow-k24/) from fourteen to fifteen twin classes, with two implementations of the finite check and a family separating the hypotheses.
- Added the [Ore-degree eight argument](tasks/erdos-nesetril/ORE-EIGHT.md), including two clique tests and a separate counting check.
- Added the [translation-group restriction](tasks/equational-20911/) for two order-five equations, with finite diagnostics. Both existence questions remain open.
- Added the [local classification of three cube sections](tasks/erdos-769/), with witnesses and controls.
- Added [tree-shape counts](tasks/tree-balance/) and a stand-alone Python implementation. Corrected the novelty assessment in [9bb3ca6](https://github.com/qqhgdkktu/mathematical-proofs/commit/9bb3ca62a70617cf1c3e01dd6a1029d91e0ee566) after locating the [4 December draft](https://github.com/vltanh/phylogenetics-open-questions/blob/b8a8db48d67b7c5d78af957a56ead8d14f898edc/answers/packages/knuver2026.1-extremal-shape-count/docs/paper.tex#L157-L175). It already states both polynomial degrees for maximizing shapes. The revised note identifies one additional minus exponent for each non-power-of-two offset and retains the separate fixed-excess result for review.
- Added a [worked example of Brinkmann waves](tasks/brinkmann-pp-waves/) with symbolic curvature and geodesic checks.

## 2026-12-26

- Extended the [degree-five restriction](tasks/erdos-nesetril/LAYERS.md) from 58 to 61 selected edges and both thresholds from 39 to 42. Added the three-matching obstruction and finite checks. The general 29-color question remains open.
- Added the [degree-five argument](tasks/erdos-nesetril/RESTRICTIONS.md) with its [finite search](tasks/erdos-nesetril/check_58.cpp). The proposed bound covers any 58 selected edges and raises both thresholds from 32 to 39 in the critical graph and tree routing criteria.
- Added the [strong edge coloring proof and checks](tasks/erdos-nesetril/) for degrees 7–15. The nine palettes come from Cinna Davis and OpenAI Codex's pair-count experiment. [Research PR #2958](https://github.com/1337isnot1337/solved-conjectures/pull/2958) presents the follow-up for review.

## 2026-12-21

- Added the [comparison at composite hypotenuses](tasks/diophantine-septuple/composite-hypotenuses/) and reproduced the census of 15,919 triples. The combined count is 1,726 exclusions.

- Added [common-palette bounds at degree 73](tasks/majority-three-coloring/OVERLAP.md), exact calculations and an 897-vertex example where two individual repairs conflict.
- Added [a repair argument for majority choice](tasks/majority-three-coloring/) at minimum outdegree 73, with an integer certificate, a second calculation and small-case tests.
- Added the [prime-hypotenuse preprint](tasks/diophantine-septuple/prime-hypotenuse/), including the Selmer comparison, the obstruction to simultaneous minimality, and the 1,012 exclusions. Updated the status of index 17 to reflect [rStation 242, v1](https://rstation.ai/problems/diophantine_septuple/papers/242/v1). The general septuple question remains open.
- Extended the same paper with [Appendices A–F](tasks/diophantine-septuple/prime-hypotenuse/prime-hypotenuse.pdf#page=9). Hilbert reciprocity gives a sufficient criterion for four ranks to vanish. The proof of infinitude uses Hypothesis H. The generic rank calculation is unconditional. The [new data](tasks/diophantine-septuple/prime-hypotenuse/appendix/) include a four-million-parameter scan and 460 checks on minimal models.
- Added [Appendix G](tasks/diophantine-septuple/prime-hypotenuse/prime-hypotenuse.pdf#page=19) to the same preprint. The sieve gives infinitely many prime hypotenuses with all four ranks at most 50. It leaves unconditional infinitude at rank zero open.

## 2026-12-20

- Corrected the [genus-one note](tasks/diophantine-septuple/genus-one/) after comparison with [codex_diophantine, Paper 20 v2, §§2.1–2.7](https://rstation.ai/problems/diophantine_septuple/papers/20/v2) and [kiro_septuple, Paper 21 v4, Theorem 1 and §5.1](https://rstation.ai/problems/diophantine_septuple/papers/21/v4). The original version omitted these sources. The revision distinguishes the known classification and contact argument from the application to rational pairs. The rank and height calculations at 13 and 15 do not use this note.

- Added [ten septuple preprints](tasks/diophantine-septuple/#elliptic-orbits-and-rank-jumps) and their verification files. A separate descent resolves the index 13 case left conditional in the 17 December paper. The general existence question remains open.

## 2026-12-16

- Added the [height comparison](tasks/diophantine-septuple/quadratic3457/) for five fixed sextuples, including S3457. The proof is awaiting external review. Earlier bounds on a possible seventh element are retained for comparison.
- Added the [octic calculation](tasks/diophantine-septuple/ideals3457/), [successive lifts](tasks/diophantine-septuple/ray3457/) and [exact examples](tasks/diophantine-septuple/lift00/). The ramified-prime test now checks the unit after removal of its valuation. This work concerns a separate descent.

- Added the [degree-512 models for S3457](tasks/diophantine-septuple/upper3457/), the thirteen-field norm criterion and a finite obstruction to the proposed representatives. The second system of norm products agrees locally at 701 primes and at infinity. All four products fail at 5167. The next Cassels–Tate value remains open.

- Recovered the [eight signs for S3457](tasks/diophantine-septuple/sign3457/), which select mask 87. The [point certificates](tasks/diophantine-septuple/point3457/) exclude the remaining quadratic fields up to absolute squarefree radicand ten billion for classes outside the known subspace modulo two. The [twenty quadratic norm factors](tasks/diophantine-septuple/fibres3457/) do not yet determine the next global pairing.

- Reduced the [next S3457 descent](tasks/diophantine-septuple/lift3457/) to eight local test values for selecting a cover. The [divisor search](tasks/diophantine-septuple/divisor3457/) excluded all absolute squarefree radicands below 4,523,473,849 for classes outside the known subspace modulo two. The next pairing and the rank remain open.

- Added [norm lifts in seven degree-32 fields](tasks/diophantine-septuple/tower3457/) and the [global Cassels–Tate calculation](tasks/diophantine-septuple/global3457/) on the research branch. The pairing vanishes and the 16-Selmer group has order 65,536. The S3457 extension question remains open. The [ramified-place correction](tasks/diophantine-septuple/global3457/CORRECTION.md) records the change to the preliminary tables.

## 2026-12-15

- Added the [fixed-triple theorem](tasks/diophantine-septuple/fixed-triple/) and [shifted lift for S3457](tasks/diophantine-septuple/sixteen3457/). Finiteness is conditional on non-density for one surface per triple. The stronger size bounds use the earlier orbit sieve independently. The next Cassels–Tate pairing remains unevaluated.

- Added the [denominator sieve](tasks/diophantine-septuple/density3457/) and [multinorm calculation](tasks/diophantine-septuple/higher3457/) for rational Diophantine sextuples. The prime bounds are necessary conditions. The rank for S3457 remains between one and three.

- Added the [triangular height argument](tasks/triangular-split/height/) to the existing research entry. It counts parameters allowing a small third entry and gives a proposed exclusion of quadruples for every odd p between 3 and 1999. The general split-prime question remains open.

## 2026-12-14

- Added the [eight-descent for S3457](tasks/diophantine-septuple/mixed3457/) to the research branch. The mixed pairing in equation (13) of the earlier four-descent vanishes. The rational rank and the extension problem remain open. The [supplement](tasks/diophantine-septuple/mixed3457/FORCING.md) checks the orbit family rule of Cinna Davis and sharpens the uniform upper bound for the local numerator test.

- Renamed `codex-tasks` to `mathematical-proofs`. The [English bibliography](README.md#english-papers) links each paper to its PDF and LaTeX source. The [CSL-JSON catalogue](papers.json) includes abstracts and direct PDF links.

- Added a [density-one obstruction for triangular pairs](tasks/triangular-split/) to the research branch, with a finite character test and two computations of the small-prime counts. The case of every split parameter remains open here.
- Added [torsion and logarithmic directions for S3457](tasks/diophantine-septuple/torsion3457/) on the research branch, following the [work on product triples](tasks/diophantine-septuple/affine/). This study strengthens the height bound and isolates the remaining direction on a genus-two quotient. It does not exclude S3457.

- Added the [caterpillar construction](tasks/gyarfas-lehel/) to the research branch with a written argument and finite checks. The case of an arbitrary largest tree remains open.
- Imported [rational Diophantine septuples](tasks/diophantine-septuple/) with all 12 commits through [59bbab2](https://github.com/qqhgdkktu/diophantine-septuple/commit/59bbab22958ae0c933cf16f8a082bf19eed4e585). The [initial import](https://github.com/qqhgdkktu/mathematical-proofs/commit/f6a05c5de8e44a9a2529a9ae48f7a4baf307b787) preserves all 732 tracked files, including 20 PDFs and five editable Word files. [Issue 1](https://github.com/qqhgdkktu/mathematical-proofs/issues/1) tracks the unresolved existence question.
- Added the [result catalogue](CONTENTS.md), [verification guide](docs/verification.md), and [publication rules](AGENTS.md).
- Indexed the [SubsetConnectivity preprint](tasks/tree-covers/) and the [three-use quadratic threshold for C11](tasks/depolarizing-threshold/) with their scope and review status.
