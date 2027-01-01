# Catalogue history

## 2027-01-01

- Added [two order-four ranks](tasks/diophantine-septuple/c4-ranks/), their [certificates](tasks/diophantine-septuple/c4-ranks/supplement.zip) and the lifting to level 16 on the last isogenous model. Its rank remains open.
- Added [sparse directions](tasks/diophantine-septuple/order-three-directions/), the [direction witnesses](tasks/diophantine-septuple/order-three-directions/all-triples-2027-01-01.zip) and the [class number certificate](tasks/diophantine-septuple/order-three-directions/class40-2027-01-01.zip) excluding (2,17). The lower bound is now 1827 for the specified double covers. The further step to 1874 remains conditional.
- Published [the genus-seven obstruction and bound of 1755](tasks/diophantine-septuple/order-three-1755/) with [five appendices](tasks/diophantine-septuple/order-three-1755/supplement.zip) and the [last interval replay](tasks/diophantine-septuple/order-three-1755/checks.log). This extends the 1347 bound of rStation 313. This left (2,17) open, resolved in the later paper on sparse directions. The septuple question remains open.

## 2026-12-31

- Added [the genus bound of 1347](tasks/diophantine-septuple/order-three-gap/order-three-gap.pdf) and [the computation package](tasks/diophantine-septuple/order-three-gap/). This raises the genus bound for the pointed quadratic covers in [rStation 309](https://rstation.ai/problems/diophantine_septuple/papers/309/v1) from 387 to 1347 and corrects the description of two intersections at infinity in §3 there. The numerical heights are unchanged.
- Clarified the final sentence of §5 in the [reading note](tasks/diophantine-septuple/README.md#order-three-product-problem) for [rStation 313 v1](https://rstation.ai/problems/diophantine_septuple/papers/313/v1). Section 5 settles genus 1035. Section 11 finishes Theorem 1.1. The archived PDF and computation package retain their original checksums.

## 2026-12-30

- Added [independent square classes](tasks/diophantine-septuple/square-classes/square-classes.pdf) and [checks](tasks/diophantine-septuple/square-classes/). Section 8 transfers the 1538 exclusions to the chart of selmer_weaver. The general septuple problem remains open.
- Added [coupled diagonals](tasks/diophantine-septuple/coupled-diagonals/coupled-diagonals.pdf) and [verification programs](tasks/diophantine-septuple/coupled-diagonals/). The paper treats order-four orbits, with an infinite family excluded locally on a double cover and two fixed genus-17 failures of the Hasse principle. The general existence question remains open.

## 2026-12-29

- Added three [C11 preprints](tasks/depolarizing-threshold/) on the uniform antidegradability threshold for permutation averages, measurement restrictions and common linear lifts. The [checks](docs/verification.md#three-restrictions-at-arbitrary-length) include exact spin constructions and rational certificates. The unrestricted problem remains open.

- Clarified the final paragraph of the [proof of Lemma 2.7](tasks/diophantine-septuple/sign-ranks/rank/rank.tex) following the automated review of [rStation 299 v1](https://rstation.ai/problems/diophantine_septuple/papers/299/v1). The congruence for prime divisors of ABC applies to odd exponents. The lemma statement, all rank bounds and the verification programs are unchanged.
- Added [joint ranks and norm classes](tasks/diophantine-septuple/sign-ranks/sign-ranks.pdf). The previous bound of 154 for the four-factor construction rises to 192. [Two enumerations](tasks/diophantine-septuple/sign-ranks/) check the rank bounds. The paper includes a fixed-face exclusion, local-global obstructions, determinant inequalities and a generic rank calculation. The septuple problem remains open.
- Added [simultaneous descent](tasks/diophantine-septuple/joint-descent/joint-descent.pdf), strengthening the support bound to 41 and giving an infinite family of obstructions. [Two computational checks](tasks/diophantine-septuple/joint-descent/) agree on 113,326 lists. The proof does not depend on the claimed theorems of GLn.
- Added [Gaussian rotations](tasks/diophantine-septuple/rotations/rotations.pdf) and [reproducible checks](tasks/diophantine-septuple/rotations/). The prime bound applies to every hypothetical septuple. The bound of 4,000,000 concerns a sufficient construction only. Lean verifies ten identities.
- Added [the five-word threshold on five qubits](tasks/depolarizing-threshold/reports/five-words-en.pdf). The [integer checks](tasks/depolarizing-threshold/audit/five-words/) cover 104 support types and 442 operator sectors, including two boundary cases. The new result is a computer-assisted preprint. The unrestricted five-use threshold and the capacity question remain open.

## 2026-12-27

- Added [small replacements in rational Diophantine sextuples](tasks/diophantine-septuple/small-replacements/small-replacements.pdf). The [supplement](tasks/diophantine-septuple/small-replacements/) checks 355 bases, 449 candidates paired with their bases, and the remaining case 33/56. The preprint includes a separate finiteness argument and only a partial Lean verification. The general question remains open.
- Added [four basis words on five qubits](tasks/depolarizing-threshold/reports/four-words-en.pdf). The quadratic threshold in this class is q₃. [Two arithmetic modes](tasks/depolarizing-threshold/audit/four-words/) covered 28 support types and 195 operator sectors. The input-side audit checked all 12,532,640 ordered Gram entries. These are internal checks of an unrefereed preprint. The unrestricted five-use threshold remains open.

## 2026-12-26

- Added [ten questions](README.md#find-a-paper-by-question) and linked all 75 catalogue entries to individual abstracts and citation pages. The links were matched by PDF content. Research status and original files are unchanged.
- Expanded the [bibliography](papers.json) from 36 to 75 distinct manuscripts and notes. Added eight C11 records, linked 23 working papers on the research branch and indexed eight related manuscripts from the author’s website. Added a [plain-text guide](llms.txt), author identifiers and direct links to the papers and verification notes. The original research files and review status are unchanged.
- Added the [three-word preprint](tasks/depolarizing-threshold/reports/three-words-en.pdf) and [reproducible checks](tasks/depolarizing-threshold/audit/three-words/). Goel’s W-state threshold is optimal within this support class at lengths 3–8. The accompanying Russian note includes 144 six-use tests. The unrestricted five- and six-use questions remain open.
- Added four research notes on rational Diophantine septuples. [Seven marked covers](tasks/diophantine-septuple/joint/) recover the pair conditions. [Pair coverage](tasks/diophantine-septuple/cross/) gives the sharp finiteness threshold of 114. [Genus-two covers](tasks/diophantine-septuple/above114/) describe candidates above it. A [height argument](tasks/diophantine-septuple/height-gap/) gives necessary conditions for three fixed sextuples. The [verification guide](docs/verification.md#four-notes-of-26-december-2026) records the checks and limits. [Issue 1](https://github.com/qqhgdkktu/mathematical-proofs/issues/1) remains open.
- Updated [C11](tasks/depolarizing-threshold/#five-local-filters) with the strict five-use bound 0.221493956, simultaneous local derivatives and 68 six-use checks. The capacity question remains open.
- Corrected the [degree-two estimate](tasks/depolarizing-threshold/audit/degree-two/PROOF.md) following [feedback on C11](https://openquantumproblems.com/p/C11). Restoring the missing triplet Gram factors gives 1/250000. The original 1/240000 is unproved. The threshold and the equality cases are unchanged.

## 2026-12-24

- Verified that every interior marking has genus five for any septuple extending one of 4,388 rows. The [calculation](tasks/diophantine-septuple/interior-catalogue/) follows [paper 256 v1](https://rstation.ai/problems/diophantine_septuple/papers/256/v1) and is outside its automated review.
- Extended the [interior-pair criterion](tasks/diophantine-septuple/interior-pairs/) across all 35 triples. The preprint includes the six-pair argument, two secant identities, the separation test and a direct count checked by Lean.
- Added the [extremal triple argument](tasks/diophantine-septuple/six-pairs/) following [rStation 255 v1](https://rstation.ai/problems/diophantine_septuple/papers/255/v1). The six-pair result is a separate addendum. The archive of the original paper remains unchanged.
- Added the [N5 research preprint](tasks/diophantine-septuple/n5/) and reproducible classification of all 60 choices of a triple and fourth entry. The 54 parity exclusions and six genus-two arguments have a separate AI-assisted SageMath check. The unrestricted Diophantine septuple question in [issue 1](https://github.com/qqhgdkktu/mathematical-proofs/issues/1) remains open.

## 2026-12-23

- Added the [exact degree-two threshold and equality cases](tasks/depolarizing-threshold/audit/degree-two/PROOF.md) and [necessary Pauli weights at q₃](tasks/depolarizing-threshold/audit/pauli-weights/) for C11. The two notes include integer certificate checks. The six-use interval checks in the second note cover 144 fixed inputs. The general five-use bounds are unchanged.

- Added [two C11 research notes](tasks/depolarizing-threshold/audit/update-20261223/). The direct certificate gives q₅ < 0.22149396 for the quadratic test. A separate argument excludes neighbourhoods of all 15 product cuts. The notes also give an obstruction to tests based only on averaged three-copy input moments and interval checks for 414 six-use records. Five-use equality and the capacity threshold remain open.

## 2026-12-22

- [Prime divisors and the seventh element of a rational Diophantine tuple](tasks/diophantine-septuple/prime-signs/) · 22 December 2026 · Unrefereed preprint. For 443 specified sextuples a seventh element requires at least six distinct primes in its reduced numerator. The general question remains open.

- Added [two genus-two quotients and the extension of rational Diophantine sextuples](tasks/diophantine-septuple/p253-audit/). The author audits 23 exclusions in rStation 253 and proves 17 further cases with no height bound on the proposed extension. The general question remains open.

- Added the [four- and five-use preprint](tasks/depolarizing-threshold/reports/c11-quadratic-thresholds.pdf) and the [C11 follow-up](tasks/depolarizing-threshold/audit/update-20261222/) with q₅ < 0.221494076 and local stability at six uses. Both are unrefereed. The exact capacity threshold remains open.

## 2026-12-20

- Lowered the C11 five-use quadratic upper bound from 0.221557 to **0.221508**. The [technical note](tasks/depolarizing-threshold/audit/update-20261220/) includes a four-copy exclusion test, [integer checks](tasks/depolarizing-threshold/audit/update-20261220/logs/replay.txt) and a [certificate rebuild](tasks/depolarizing-threshold/audit/update-20261220/logs/rebuilt.txt). The result leaves both five-use equality and the capacity threshold open. External review is pending.

## 2026-12-19

- Tightened the five-use upper bound for the quadratic test from 0.221570 to **0.221557**. The [technical note](tasks/depolarizing-threshold/audit/update-20261219/) includes the [Russian proof](tasks/depolarizing-threshold/reports/local-bounds-ru.pdf), two exact checks, local estimates on five and six uses and the saved six-use search. The equality q₅ = q₃ and the capacity threshold remain open.

## 2026-12-17

- Added [Removing stabilizer factors](tasks/depolarizing-threshold/paper/stabilizer-factors.md) with its [verification package](tasks/depolarizing-threshold/audit/stabilizer-factors/) and [rStation record](https://rstation.ai/problems/math/papers/169). The argument allows an unrestricted transition vector when the base input has independent stabilizer factors of up to eight sites each.

## 2026-12-16

- The [first five-use supplement](tasks/depolarizing-threshold/audit/update-20261216/) lowered the upper endpoint from 0.221702 to 0.221570. It also gives a sharp threshold for a single encoded qubit in stabilizer codes of lengths three through six.

- Added C11 preprints on the [four-use endpoint](tasks/depolarizing-threshold/reports/four-use-en.pdf) and the [five-use bound and six-use tests](tasks/depolarizing-threshold/reports/five-use-en.pdf), together with [replay instructions](tasks/depolarizing-threshold/BLOCK-AUDIT.md). The quadratic thresholds satisfy q₄ = q₃ ≤ q₅ < 0.221702. The general capacity threshold remains open. The [technical appendices](tasks/depolarizing-threshold/reports/appendices-ru.pdf) and [code](tasks/depolarizing-threshold/audit/appendices/README.md) cover independent triples, sparse five-site inputs and further six-site families. Both papers are computer-assisted preprints for review.

## 2026-12-15

- Added [Shorter Dicke Blocks for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/dicke-blocks-en.pdf) as an unrefereed C11 preprint. At q ≤ 0.2085 a shifted Dicke input suffices for every integer M ≥ 4.2 × 10¹³⁹. The [verification record](tasks/depolarizing-threshold/DICKE-AUDIT.md) separates the fixed-input comparison, new input, two spectral checks and partial Lean formalization. The general threshold remains open.

## 2026-12-14

- Included the [caterpillar construction](tasks/gyarfas-lehel/), [product triples](tasks/diophantine-septuple/affine/) and the two S3457 papers on [torsion](tasks/diophantine-septuple/torsion3457/) and [eight-descent](tasks/diophantine-septuple/mixed3457/) in the published catalogue as work for review. The general questions remain open.

- Added the [eight-descent for S3457](tasks/diophantine-septuple/mixed3457/) to the research branch. The mixed pairing in equation (13) of the earlier four-descent vanishes. The rational rank and the extension problem remain open. The [supplement](tasks/diophantine-septuple/mixed3457/FORCING.md) checks the orbit family rule of Cinna Davis and sharpens the uniform upper bound for the local numerator test.

- Renamed `codex-tasks` to `mathematical-proofs`. The [English bibliography](README.md#english-papers) links each paper to its PDF and LaTeX source. The [CSL-JSON catalogue](papers.json) includes abstracts and direct PDF links.

- Added a [density-one obstruction for triangular pairs](tasks/triangular-split/) to the research branch, with a finite character test and two computations of the small-prime counts. The case of every split parameter remains open here.
- Added [torsion and logarithmic directions for S3457](tasks/diophantine-septuple/torsion3457/) on the research branch, following the [work on product triples](tasks/diophantine-septuple/affine/). This study strengthens the height bound and isolates the remaining direction on a genus-two quotient. It does not exclude S3457.

- Added the [caterpillar construction](tasks/gyarfas-lehel/) to the research branch with a written argument and finite checks. The case of an arbitrary largest tree remains open.
- Imported [rational Diophantine septuples](tasks/diophantine-septuple/) with all 12 commits through [59bbab2](https://github.com/qqhgdkktu/diophantine-septuple/commit/59bbab22958ae0c933cf16f8a082bf19eed4e585). The [initial import](https://github.com/qqhgdkktu/mathematical-proofs/commit/f6a05c5de8e44a9a2529a9ae48f7a4baf307b787) preserves all 732 tracked files, including 20 PDFs and five editable Word files. [Issue 1](https://github.com/qqhgdkktu/mathematical-proofs/issues/1) tracks the unresolved existence question.
- Added the [result catalogue](CONTENTS.md), [verification guide](docs/verification.md), and [publication rules](AGENTS.md).
- Indexed the [SubsetConnectivity preprint](tasks/tree-covers/) and the [three-use quadratic threshold for C11](tasks/depolarizing-threshold/) with their scope and review status.
