# Mathematical Proofs by Mikita Aharodni

[Questions](#find-a-paper-by-question) · [Full catalogue](CONTENTS.md) · [English papers](#english-papers) · [Working notes](#research-in-progress) · [Research branch papers](#research-branch-papers) · [Related papers](#related-papers) · [Russian editions](#russian-editions)

This collection brings together mathematical preprints by [Mikita Aharodni](https://mikitaaharodni.com/research/) and reproducible checks developed with **OpenAI Codex**. The preprints are unrefereed. The [verification guide](docs/verification.md) distinguishes written proofs, finite computations and Lean 4 results.

**Find a paper.** Search the [bibliography](papers.json) by title, keyword or abstract. [Download CSL-JSON](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/papers.json) for citation software or follow the [plain-text guide](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/llms.txt) for direct access without JavaScript.

**Author.** [ORCID 0009-0004-6635-1169](https://orcid.org/0009-0004-6635-1169) · [Google Scholar](https://scholar.google.com/citations?user=u-lpaV0AAAAJ) · Also known as Nikita Ogorodniy (Никита Огородний).

## Find a paper by question

[Search the abstracts](https://mikitaaharodni.com/research/#papers) or [browse questions in Russian](https://mikitaaharodni.com/ru/research/#questions). The paper lists below pair each PDF with its abstract, citation and review status.

| Question | What the paper covers |
| --- | --- |
| [Does a rational Diophantine septuple exist?](https://mikitaaharodni.com/research/diophantine-septuple/) | The FrontierMath problem remains open. See the [Konavle curve, known sextuples and the S3457 orbit](tasks/diophantine-septuple/) for exclusions in specific families. |
| [When does a qubit depolarizing channel lose quantum capacity?](https://mikitaaharodni.com/research/depolarizing-threshold/) | [Open Quantum Problems C11](tasks/depolarizing-threshold/) includes positive-rate bounds, Dicke blocks and sharp quadratic thresholds for inputs with three, four or five basis words. The exact capacity threshold remains open. |
| [How many spanning trees cover every vertex subset?](https://mikitaaharodni.com/research/tree-covers/) | The [SubsetConnectivity preprint](tasks/tree-covers/) proposes n − 2 for n ≥ 4. The phylogenetic star formulation relates the problem to cherry-picking sequences. |
| [How large are removable matchings in 3-connected cubic graphs?](https://mikitaaharodni.com/research/cubic-matching/) | The proposed answer to [Chu–Fujita Problem 5.2](#removable-matchings-in-cubic-graphs) guarantees at least ⌈2n/5⌉ edges while preserving 2-connectivity in simple graphs. |
| [Can two outputs identify a catenary compartmental model?](https://mikitaaharodni.com/papers/catenary-identifiability/two-output-catenary-identifiability.html) | The [placement criterion](#structural-identifiability-of-catenary-compartmental-models) concerns generic local identifiability. Other papers examine global ambiguity and a third observation. |
| [Can a caterpillar be packed with all smaller paths?](tasks/gyarfas-lehel/) | A special case of Gyárfás–Lehel tree packing with at least two spine vertices and a leaf at each. |
| [When can a triangular pair extend to a quadruple?](tasks/triangular-split/) | A density-one obstruction for triangular D(n)-quadruples with split prime factors. The unrestricted case remains open. |
| [How many colors suffice for strong edge coloring in degree five?](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/erdos-nesetril/README.md) | Working notes on the Erdős–Nešetřil conjecture, including a bound for 61 selected edges. |
| [Which digraphs admit a majority three-coloring?](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/majority-three-coloring/README.md) | A partial majority list coloring result with minimum outdegree 73 and at most 4,874 vertices. |
| [What is the wild number of a complete graph?](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/wild-number/README.md) | Conditional results for three-point teams, including orders 15, 21, 27 and 33. |

## Results

| Problem | Result and scope | Verification |
| --- | --- | --- |
| [SubsetConnectivity and phylogenetic star covers](tasks/tree-covers/) | The [proposed proof](tasks/tree-covers/proof/proof.md) gives a minimum of **c(n) = n − 2** spanning trees for n ≥ 4. Every nonempty vertex subset must induce a connected subgraph in at least one tree. For shortest cherry-picking sequences, see [Kollmann, Murakami and Suzuki, §7](https://arxiv.org/abs/2608.19916v2). | 🟡 [Partial Lean proof](tasks/tree-covers/lean/) · [Finite check of c(9) = 7](tasks/tree-covers/checks/independent.md) |
| [Qubit depolarizing channel capacity (C11)](tasks/depolarizing-threshold/) | [Permutation averages](tasks/depolarizing-threshold/reports/broadcast-en.pdf) are antidegradable uniformly over partitions into blocks of at least two qubits at q ≥ 0.243070. [Restricted readout](tasks/depolarizing-threshold/reports/readout-en.pdf) and [basis-dependent lifts](tasks/depolarizing-threshold/reports/shared-en.pdf) give separate fidelity bounds at every length. With [at most five basis words on five qubits](tasks/depolarizing-threshold/reports/five-words-en.pdf), the quadratic threshold is q₃. For [at most three basis words on 3–8 qubits](tasks/depolarizing-threshold/reports/three-words-en.pdf), the sharp quadratic threshold is qW ≈ 0.2213899495612. The quadratic test has **q₄ = q₃ ≈ 0.22139222157712458** for arbitrary complex inputs and **[q₃ ≤ q₅ < 0.221493956](tasks/depolarizing-threshold/audit/update-20261226/)**. For [all overlapping one- and two-site operator terms](tasks/depolarizing-threshold/audit/degree-two/PROOF.md) on five qubits the threshold is exactly 3(1 − 1/√2)/4. The [Dicke result](tasks/depolarizing-threshold/reports/dicke-blocks-en.pdf) gives positive coherent information at q ≤ 0.2085 for all integer M ≥ 4.2 × 10¹³⁹. The [capacity threshold](https://openquantumproblems.com/p/C11) remains open. | [Degree-two checks](tasks/depolarizing-threshold/audit/degree-two/logs/replay.log) · [Pauli weights](tasks/depolarizing-threshold/audit/pauli-weights/) · [Five-use bound](tasks/depolarizing-threshold/audit/update-20261226/logs/exact.log) · [Earlier bounds](tasks/depolarizing-threshold/BLOCK-AUDIT.md) · [Earlier Lean coverage](tasks/depolarizing-threshold/README.md#lean-statements-and-scope) · [Dicke checks](tasks/depolarizing-threshold/DICKE-AUDIT.md) |
| [Rational Diophantine septuples (FrontierMath)](tasks/diophantine-septuple/) | The [Konavle equations](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) yield **32 rational affine solutions**, all degenerate. The [extension papers](tasks/diophantine-septuple/unbounded/extensions.pdf) exclude **66 fixed sextuples** at all heights. S3457 and [Dujella’s general D(1)-septuple problem](https://dujella.github.io/pdf/open2.pdf#page=9) remain open. | 🟢 [Partial Lean proofs](tasks/diophantine-septuple/formal/) · [SageMath and other checks](tasks/diophantine-septuple/AUDIT.md) |

## Research in progress

The following notes give partial results. The [research branch](https://github.com/qqhgdkktu/mathematical-proofs/tree/research) tracks work in progress.

- **Triangular pairs with split prime factors.** For almost all primes in each of the classes 1 and 7 modulo 8, the proposed proof forces every third entry to be divisible by the square of the parameter. This excludes a fourth entry by the two-entry obstruction. ⬜ Written argument and exact examples. [Proof and checks](tasks/triangular-split/)
- **Gyárfás–Lehel tree packing.** A proposed construction packs a caterpillar with paths of all smaller orders when the spine has at least two vertices and each carries at least one leaf. The general tree packing conjecture remains open. ⬜ No Lean formalization. [Argument and finite checks](tasks/gyarfas-lehel/)
- **Coupled diagonals.** [The preprint](tasks/diophantine-septuple/coupled-diagonals/) classifies the five marked points and excludes infinitely many order-four bases at 73. Two genus-17 curves have local points everywhere and no rational points. The general problem remains open.
- **Joint ranks and norm classes.** [The preprint](tasks/diophantine-septuple/sign-ranks/) raises a necessary sum of six Jacobian ranks from 154 to 192 for the four-factor construction and proves generic rank three for an elliptic fibration of Gibbs sextuples. The general problem remains open.
- **Simultaneous descent.** [The new preprint in Russian](tasks/diophantine-septuple/joint-descent/) strengthens the prime bound from 29 to 41 without a height bound. A fixed choice of square classes across primes also excludes an infinite family of configurations. The general existence problem remains open.
- **Gaussian rotations.** For any hypothetical septuple, some 1 + x² has valuation outside 4ℤ at a prime at least 29. Prescribing the fourth-power classes 457 and 3490 gives a [locally soluble triangle with no rational realization](tasks/diophantine-septuple/rotations/). Lean checks ten identities. The general question remains open.
- **Tests for a seventh entry.** For any fixed rational Diophantine sextuple, only finitely many candidates pass [more than 114 of 210 groups of square tests](tasks/diophantine-septuple/cross/cross.pdf). Infinitely many pass exactly 114 while failing every new pair. [Seven marked covers](tasks/diophantine-septuple/joint/) recover all 21 conditions. [Twenty-one genus-two curves](tasks/diophantine-septuple/above114/) cover the candidates above the threshold. A separate [height bound](tasks/diophantine-septuple/height-gap/) concerns three specific sextuples.
- **Seventeen further sextuple exclusions.** The [preprint and verification package](tasks/diophantine-septuple/p253-audit/) audit 23 exclusions in rStation 253 and prove 17 further cases. The result accounts for 40 of 72 selected sextuples.
- [Prime divisors and the seventh element of a rational Diophantine tuple](tasks/diophantine-septuple/prime-signs/) · 22 December 2026 · Unrefereed preprint. For 443 specified sextuples a seventh element requires at least six distinct primes in its reduced numerator. The general question remains open.
- **Interior pairs.** In any rational Diophantine septuple at least 53 of the 210 choices of a triple and a complementary pair give genus-five curves with rational points. The [order criterion](tasks/diophantine-septuple/interior-pairs/interior-pairs.pdf) leaves the parameter unbounded. [Lean checks](tasks/diophantine-septuple/interior-pairs/Orders.lean) cover the four counts. For any extension of one of [4,388 tabulated sextuples](tasks/diophantine-septuple/interior-catalogue/), all interior markings give genus five, hence at least 63 do.
- **Six complementary pairs.** The [addendum](tasks/diophantine-septuple/six-pairs/six-pairs.pdf) to [rStation 255](https://rstation.ai/problems/diophantine_septuple/papers/255/v1) uses the two extremes and one interior entry to give a genus-five construction for every pair of the other four. The [inequality](tasks/diophantine-septuple/six-pairs/SixPairs.lean) is checked in Lean. The existence of a rational Diophantine septuple remains open.
- **Two extensions of a quadruple.** The [N5 preprint](tasks/diophantine-septuple/n5/n5.pdf) classifies all 60 marked regularity cases. Four admit nonzero pairs, each unique up to order. The [checks](tasks/diophantine-septuple/n5/) include an independent SageMath implementation. The seventh-entry problem for the fixed sextuple remains open.
- **Rational Diophantine 7-tuples.** The [product triples and affine obstructions note](tasks/diophantine-septuple/affine/) adds six fixed exclusions to the 66 above. The [S3457 study](tasks/diophantine-septuple/torsion3457/) gives necessary conditions for a seventh entry. A [further descent](tasks/diophantine-septuple/mixed3457/) finds a vanishing Cassels–Tate pairing and an eight-Selmer group of order 8192. [Open question](https://github.com/qqhgdkktu/mathematical-proofs/issues/1)

### Other open problems

These notes on the research branch give partial or conditional results. Each link opens the statement and the limits of the argument.

- [Strong edge coloring and the Erdős–Nešetřil conjecture](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/erdos-nesetril/README.md) · Selected edges in degree five and bounds in degrees seven through fifteen.
- [Majority three-coloring of digraphs](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/majority-three-coloring/README.md) · List coloring for minimum outdegree 73 through order 4,874.
- [Wild number of complete graphs](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/wild-number/README.md) · Conditional bounds from three-point teams.
- [How often can a triangular pair extend?](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/triangular-split/height/README.md) · Height estimates and a finite check for the first 999 odd parameters.

## English papers

Titles link to the papers in PDF or Markdown. The TeX links give the source as plain text. The [catalogue](CONTENTS.md) links to the original questions, Russian editions and verification records.

### Graph theory and quantum information

| Paper | Source |
| --- | --- |
| [The Minimum Number of Trees Covering Every Vertex Subset](tasks/tree-covers/docs/tree-covers-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/tree-covers/docs/tree-covers-en.tex) · [Abstract](https://mikitaaharodni.com/papers/tree-covers/tree-covers-en.html) |
| [A sharp antidegradability threshold for permutation-averaged blocks of depolarizing channels](tasks/depolarizing-threshold/reports/broadcast-en.pdf) | [TeX](tasks/depolarizing-threshold/paper/broadcast-en.tex) · [Verification](tasks/depolarizing-threshold/audit/broadcast/README.md) · [Russian PDF](tasks/depolarizing-threshold/reports/broadcast-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-29/broadcast-en.html) |
| [Measurement restrictions on decoding the qubit depolarizing channel](tasks/depolarizing-threshold/reports/readout-en.pdf) | [TeX](tasks/depolarizing-threshold/paper/readout-en.tex) · [Verification](tasks/depolarizing-threshold/audit/readout/README.md) · [Russian PDF](tasks/depolarizing-threshold/reports/readout-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-29/readout-en.html) |
| [Common linear lifts of measurements for the qubit depolarizing channel](tasks/depolarizing-threshold/reports/shared-en.pdf) | [TeX](tasks/depolarizing-threshold/paper/shared-en.tex) · [Verification](tasks/depolarizing-threshold/audit/shared/README.md) · [Russian PDF](tasks/depolarizing-threshold/reports/shared-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-29/shared-en.html) |
| [The sharp five-word threshold for five uses of the qubit depolarizing channel](tasks/depolarizing-threshold/reports/five-words-en.pdf) | [TeX](tasks/depolarizing-threshold/paper/five-words.tex) · [Verification](tasks/depolarizing-threshold/audit/five-words/README.md) · [Russian PDF](tasks/depolarizing-threshold/reports/five-words-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-29/five-words-en.html) |
| [Four basis words on five qubits preserve the three-use quadratic threshold](tasks/depolarizing-threshold/reports/four-words-en.pdf) | [TeX](tasks/depolarizing-threshold/paper/four-words.tex) · [Verification](tasks/depolarizing-threshold/audit/four-words/README.md) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-27/four-words-en.html) |
| [Sharp three-word thresholds for the quadratic test of the qubit depolarizing channel](tasks/depolarizing-threshold/reports/three-words-en.pdf) | [TeX](tasks/depolarizing-threshold/paper/three-words.tex) · [Verification](tasks/depolarizing-threshold/audit/three-words/README.md) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-26/three-words-en.html) |
| [Quadratic thresholds for four and five uses of the qubit depolarizing channel](tasks/depolarizing-threshold/reports/c11-quadratic-thresholds.pdf) | [TeX](tasks/depolarizing-threshold/audit/update-20261221/main.tex) · [Verification](tasks/depolarizing-threshold/audit/update-20261221/anc/README.txt) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-21/quadratic.html) |
| [Removing stabilizer factors from the quadratic test for the qubit depolarizing channel](tasks/depolarizing-threshold/paper/stabilizer-factors.md) | [PDF](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-17/stabilizer-factors.pdf) · [rStation](https://rstation.ai/problems/math/papers/169) · [Verification](tasks/depolarizing-threshold/audit/stabilizer-factors/) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-17/stabilizer-factors.html) |
| [Four Uses Preserve the Three-Use Quadratic Threshold of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/four-use-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/c268abe36d5336cd2186235effcff7c68a957a21/tasks/depolarizing-threshold/paper/four-use.tex) · [Verification](tasks/depolarizing-threshold/BLOCK-AUDIT.md) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-16/four-use-en.html) |
| [A Five-Use Bound for the Qubit Depolarizing Channel and Tests on Six Uses](tasks/depolarizing-threshold/reports/five-use-en.pdf) · [Updated bound and local estimates](tasks/depolarizing-threshold/audit/update-20261219/) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/c268abe36d5336cd2186235effcff7c68a957a21/tasks/depolarizing-threshold/paper/five-use.tex) · [Verification](tasks/depolarizing-threshold/BLOCK-AUDIT.md) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-16/five-use-en.html) |
| [Shorter Dicke Blocks for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/dicke-blocks-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/dicke.tex) · [Opening section](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/dicke-results.tex) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-15/dicke-blocks-en.html) |
| [The Exact Three-Use Quadratic Threshold for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/unrestricted.tex) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-14/three-use-threshold-en.html) |
| [The Parity Threshold for Three Uses of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/three-use-parity-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/parity.tex) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-14/three-use-parity-en.html) |
| [Positivity of the Quantum Capacity of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/depolarizing-threshold-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/preprint.tex) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/depolarizing-threshold-en.html) |

<details>
<summary><strong>Rational Diophantine septuples · Konavle and rank obstructions</strong></summary>

| Paper | Source |
| --- | --- |
| [Rational points on the Konavle curve of almost Diophantine septuples](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/konavle/konavle-exclusion.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/konavle-exclusion.html) |
| [Division by Powers of Two on Four Konavle Covers](tasks/diophantine-septuple/report/konavle.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/konavle.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/konavle.html) |
| [A quartic with unit leading coefficient on the Konavle cover 561](tasks/diophantine-septuple/case561/konavle-561.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case561/konavle-561.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/konavle-561.html) |
| [A local–global obstruction on the Konavle cover 769](tasks/diophantine-septuple/case769/konavle-769.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case769/konavle-769.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/konavle-769.html) |
| [Three failures of the Hasse principle on the Konavle cover 4096](tasks/diophantine-septuple/case4096/konavle-4096.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case4096/konavle-4096.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/konavle-4096.html) |
| [Height Bounds and Rank Obstructions for Rational Diophantine Septuples](tasks/diophantine-septuple/report/diophantine-septuple-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/diophantine-septuple-en.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/diophantine-septuple-en.html) |
| [A Dense Family of Forbidden Ratios for Rational Diophantine Quadruples](tasks/diophantine-septuple/report/prime-ratios.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/prime-ratios.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/prime-ratios.html) |

</details>

<details>
<summary><strong>Rational Diophantine septuples · Regular quintuples and extensions</strong></summary>

| Paper | Source |
| --- | --- |
| [An Antipodal Quintuple and Restrictions on Rational Diophantine Septuples](tasks/diophantine-septuple/general/antipodal.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/general/antipodal.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/antipodal.html) |
| [Four-Cycles and Irregular Extensions in Rational Diophantine Septuples](tasks/diophantine-septuple/irregular/four-cycles.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/irregular/four-cycles.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/four-cycles.html) |
| [Regular Quintuples in Rational Diophantine Septuples](tasks/diophantine-septuple/theta/regular-quintuples.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/theta/regular-quintuples.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/regular-quintuples.html) |
| [A 3-Adic Obstruction to Heptagonal Diophantine Septuples](tasks/diophantine-septuple/heptagon/heptagon.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/heptagon/heptagon.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/heptagon.html) |
| [A Common Triple in Rational Diophantine Septuples](tasks/diophantine-septuple/core/core.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/core/core.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/core.html) |
| [A Numerator Bound for a Seventh Rational Diophantine Entry](tasks/diophantine-septuple/last-pair/last-pair.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/last-pair/last-pair.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/last-pair.html) |
| [Local and global obstructions to extending rational Diophantine sextuples](tasks/diophantine-septuple/unbounded/extensions.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/unbounded/extensions.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/extensions.html) |
| [A divisibility condition on the Jacobian of a rational Diophantine sextuple](tasks/diophantine-septuple/rank3457/descent.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/rank3457/descent.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/descent.html) |

</details>

### Working papers

| Paper | Source |
| --- | --- |
| [Coupled diagonals and a missing square in order-four Diophantine orbits](tasks/diophantine-septuple/coupled-diagonals/coupled-diagonals.pdf) (EN) | [TeX](tasks/diophantine-septuple/coupled-diagonals/coupled-diagonals.tex) · [Verification](tasks/diophantine-septuple/coupled-diagonals/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-30/coupled-diagonals.html) |
| [Joint rank bounds and norm obstructions for rational Diophantine tuples](tasks/diophantine-septuple/sign-ranks/sign-ranks.pdf) (EN) | [TeX](tasks/diophantine-septuple/sign-ranks/sign-ranks.tex) · [Verification](tasks/diophantine-septuple/sign-ranks/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-29/sign-ranks.html) |
| [Совместный спуск для рациональных диофантовых семёрок](tasks/diophantine-septuple/joint-descent/joint-descent.pdf) (RU) | [TeX](tasks/diophantine-septuple/joint-descent/joint-descent.tex) · [Verification](tasks/diophantine-septuple/joint-descent/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-29/joint-descent.html) |
| [Gaussian rotations and a local-global obstruction for rational Diophantine tuples](tasks/diophantine-septuple/rotations/rotations.pdf) | [TeX](tasks/diophantine-septuple/rotations/rotations.tex) · [Verification](tasks/diophantine-septuple/rotations/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-29/rotations.html) |
| [Small replacements in rational Diophantine sextuples from points of order three](tasks/diophantine-septuple/small-replacements/small-replacements.pdf) | [TeX](tasks/diophantine-septuple/small-replacements/small-replacements.tex) · [Verification](tasks/diophantine-septuple/small-replacements/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-27/small-replacements.html) |
| [Seven midpoint covers for a rational Diophantine septuple](tasks/diophantine-septuple/joint/joint.pdf) | [TeX](tasks/diophantine-septuple/joint/joint.tex) · [Verification](tasks/diophantine-septuple/joint/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-26/joint.html) |
| [Pair coverage and positive rank in the Diophantine septuple problem](tasks/diophantine-septuple/cross/cross.pdf) | [TeX](tasks/diophantine-septuple/cross/cross.tex) · [Verification](tasks/diophantine-septuple/cross/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-26/cross.html) |
| [Genus-two covers above the 114 threshold in the rational Diophantine septuple problem](tasks/diophantine-septuple/above114/above114.pdf) | [TeX](tasks/diophantine-septuple/above114/above114.tex) · [Verification](tasks/diophantine-septuple/above114/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-26/above114.html) |
| [A height gap for extensions of three rational Diophantine sextuples](tasks/diophantine-septuple/height-gap/height-gap.pdf) | [TeX](tasks/diophantine-septuple/height-gap/height-gap.tex) · [Verification](tasks/diophantine-septuple/height-gap/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-26/height-gap.html) |
| [Two genus-two quotients and the extension of rational Diophantine sextuples](tasks/diophantine-septuple/p253-audit/paired-heights.pdf) | [TeX](tasks/diophantine-septuple/p253-audit/paired-heights.tex) · [Verification](tasks/diophantine-septuple/p253-audit/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-22/paired-heights.html) |
| [Prime divisors and the seventh element of a rational Diophantine tuple](tasks/diophantine-septuple/prime-signs/prime-signs.pdf) | [TeX](tasks/diophantine-septuple/prime-signs/prime-signs.tex) · [Verification](tasks/diophantine-septuple/prime-signs/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-22/prime-signs.html) |
| [Interior pairs in rational Diophantine septuples](tasks/diophantine-septuple/interior-pairs/interior-pairs.pdf) | [TeX](tasks/diophantine-septuple/interior-pairs/interior-pairs.tex) · [Verification](tasks/diophantine-septuple/interior-pairs/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-24/interior-pairs.html) |
| [An extremal triple for all six pairs in a rational Diophantine septuple](tasks/diophantine-septuple/six-pairs/six-pairs.pdf) | [TeX](tasks/diophantine-septuple/six-pairs/six-pairs.tex) · [Verification](tasks/diophantine-septuple/six-pairs/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-24/six-pairs.html) |
| [Two extensions of a quadruple and a fully irregular Diophantine sextuple](tasks/diophantine-septuple/n5/n5.pdf) | [TeX](tasks/diophantine-septuple/n5/n5.tex) · [Verification](tasks/diophantine-septuple/n5/) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-24/n5.html) |
| [Torsion and elliptic orbits for the rational Diophantine sextuple S3457](tasks/diophantine-septuple/torsion3457/orbits.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/torsion3457/orbits.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/orbits.html) |
| [An eight-descent on the genus-two Jacobian of S3457](tasks/diophantine-septuple/mixed3457/mixed.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/mixed3457/mixed.tex) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-14/mixed.html) |

## Research branch papers

These working papers have their own [research notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/README.md). The existence of a rational Diophantine septuple remains open. For S3457, read the [correction to the ramified local calculation](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/global3457/CORRECTION.md) with the global pairing paper.

<details>
<summary><strong>Diophantine quadruples, fixed triples and height bounds</strong></summary>

| Working paper (PDF) | Scope and checks |
| --- | --- |
| [Two-descent for rational Diophantine quadruples with a prime hypotenuse](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/prime-hypotenuse/prime-hypotenuse.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/prime-hypotenuse/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-21/prime-hypotenuse.html) |
| [Selmer comparison at composite hypotenuses and an obstruction at order four](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/composite-hypotenuses/composite.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/composite-hypotenuses/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-21/composite.html) |
| [Denominator primes in a family of rational Diophantine sextuples](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/density3457/density.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/density3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-15/density.html) |
| [Rational Diophantine septuples through a fixed triple](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/fixed-triple/triple.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/fixed-triple/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-15/triple.html) |
| [Quadratic height obstructions for five rational Diophantine sextuples](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/quadratic3457/quadratic.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/quadratic3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/quadratic-heights.html) |
| [A height criterion for rational sextuples and three genus-two quotients](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/three-quotients/quotients.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/three-quotients/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-17/three-quotients.html) |
| [Diophantine tuples over curves of genus one with three constant entries](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/genus-one/translations.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/genus-one/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-19/genus-one-translations.html) |

</details>

<details>
<summary><strong>Elliptic orbits, rank jumps and the Croatian olive family</strong></summary>

| Working paper (PDF) | Scope and checks |
| --- | --- |
| [A rank condition for extending rational Diophantine sextuples in an elliptic orbit](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/quartic13/quartic.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/quartic13/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-19/rank-condition.html) |
| [A two-isogeny descent for the orbit of 13P over a biquadratic field](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/rank13/rank.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/rank13/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/two-isogeny-descent.html) |
| [Nonextendibility of a rational Diophantine sextuple from the orbit of 13P](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/exact13/exact.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/exact13/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/exact-rank-13.html) |
| [Simultaneous rank jumps and rational Diophantine sextuples in an elliptic orbit](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/orbit-rank/orbit.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/orbit-rank/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/simultaneous-rank-jumps.html) |
| [Invariant two-torsion and twists for rational Diophantine sextuples](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/nine-ranks/cycles/cycles.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/nine-ranks/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/invariant-two-torsion.html) |
| [Regular replacements in the Croatian olive family of rational almost septuples](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/nine-ranks/olive/olive.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/nine-ranks/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/regular-replacements.html) |
| [Parity of nine Selmer bounds in an elliptic orbit of rational Diophantine sextuples](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/nine-ranks/parity/nine.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/nine-ranks/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/selmer-parities.html) |
| [Nine isogeny classes in a family of rational Diophantine sextuples](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/nine-ranks/separation.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/nine-ranks/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/nine-isogeny-classes.html) |

</details>

<details>
<summary><strong>S3457 · Divisor classes, norm equations and descent</strong></summary>

| Working paper (PDF) | Scope and checks |
| --- | --- |
| [Explicit norm lifts in seven degree-32 fields for the Diophantine sextuple S3457](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/tower3457/norms.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/tower3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/norms.html) |
| [A global Cassels–Tate pairing and the 16-Selmer group of the Jacobian attached to S3457](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/global3457/pairing.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/global3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/pairing.html) |
| [Relative covers and a norm obstruction for the next descent on S3457](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/lift3457/lift.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/lift3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/lift.html) |
| [Quadratic fields of rational divisor classes on the S3457 Jacobian](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/divisor3457/fields.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/divisor3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/quadratic-fields.html) |
| [Local signs and quadratic divisors for the Diophantine sextuple S3457](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/sign3457/signals.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/sign3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/signals.html) |
| [Degree-512 fields and norm equations for the Diophantine sextuple S3457](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/upper3457/fields.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/upper3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/degree-512-fields.html) |
| [Octic norm classes for the Diophantine sextuple S3457](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/ideals3457/ideals.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/ideals3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/octic-norms.html) |
| [Successive norm lifts for S3457 by prescribed prime ideals](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/ray3457/ray.pdf) | [Notes](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/ray3457/README.md) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-16/successive-lifts.html) |

</details>

## Related papers

These manuscripts are hosted on the [author’s website](https://mikitaaharodni.com/research/#papers). The source repositories and the papers provide their own verification records.

### Removable matchings in cubic graphs

- [Removable matchings in 3-connected cubic graphs](https://mikitaaharodni.com/papers/cubic-matching/2026-12-15/cubic-matching-en.pdf) · [Chu–Fujita Problem 5.2, proof and Lean coverage](https://github.com/qqhgdkktu/cubic-matching) · [Abstract](https://mikitaaharodni.com/papers/cubic-matching/2026-12-15/cubic-matching-en.html)

### Rational Diophantine tuples

- [Nonextendibility of a rational Diophantine sextuple from the orbit of 17P](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-21/exact17.pdf) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-21/exact17.html)
- [Nonextension at indices 13 and 15 and simultaneous rank jumps in an orbit of rational Diophantine sextuples](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/orbit-nonextension.pdf) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/orbit-nonextension.html)
- [Prime patterns and forbidden products for rational Diophantine triples](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-21/products-search.pdf) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-21/products-search.html)
- [Overlapping rational Diophantine triples with shifts of orders three and four](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/overlapping-triples.pdf) · [Abstract](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-20/overlapping-triples.html)

### Structural identifiability of catenary compartmental models

Which measurements determine the rates in a chain of compartments? The series studies local identifiability, positive solutions and the choice of a third observation in mathematical pharmacokinetics.

- [Two Outputs in a Catenary Compartmental Model](https://mikitaaharodni.com/papers/catenary-identifiability/two-output-catenary-identifiability.pdf) · [Source and Lean proof](https://github.com/qqhgdkktu/catenary-identifiability) · [Abstract](https://mikitaaharodni.com/papers/catenary-identifiability/two-output-catenary-identifiability.html)
- [Positive regular fibers of a catenary compartmental model with two outputs](https://mikitaaharodni.com/papers/catenary-identifiability/positive-multiplicity.pdf) · [Abstract](https://mikitaaharodni.com/papers/catenary-identifiability/positive-multiplicity.html)
- [Choosing a third observation in a catenary compartmental model (Russian PDF)](https://mikitaaharodni.com/papers/catenary-identifiability/third-observation-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/catenary-identifiability/third-observation-ru.html)

## Russian editions

The bibliography preserves the original titles and languages. These English labels link directly to Russian notes on the qubit depolarizing channel (C11).

<details>
<summary><strong>Five qubits · Local estimates, Pauli weights and product inputs</strong></summary>

- [Five local filters and an improved five-use bound](tasks/depolarizing-threshold/reports/c11-filters-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-26/filters.html)
- [The exact degree-two threshold on five qubits](tasks/depolarizing-threshold/reports/c11-degree-two-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-23/degree-two.html)
- [Three necessary Pauli weights](tasks/depolarizing-threshold/reports/c11-pauli-weights-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-23/pauli-weights.html)
- [Uniform radii for all 15 cuts](tasks/depolarizing-threshold/reports/c11-radius-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-23/radius.html)
- [Product inputs and multiple critical triples](tasks/depolarizing-threshold/reports/c11-products-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-23/products.html)
- [Five-use variance and stability of two triples](tasks/depolarizing-threshold/reports/c11-branches-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-22/branches.html)
- [Excluding neighbourhoods of equality states](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-20/five-qubits.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-20/five-qubits.html)
- [Local bounds for the five-qubit threshold](tasks/depolarizing-threshold/reports/local-bounds-ru.pdf) · [Abstract](https://mikitaaharodni.com/papers/depolarizing-threshold/2026-12-19/local-bounds-ru.html)

</details>

For translations and technical appendices, see [quantum information](tasks/depolarizing-threshold/README.md), [Diophantine septuples](tasks/diophantine-septuple/README.md#по-русски) and [tree covers](tasks/tree-covers/README.md).

## Citation and review

The [CSL-JSON bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/papers.json) lists the author, date, archive, language, keywords, abstract and PDF for each indexed manuscript. Additional arguments and computational notes appear in the [problem catalogue](CONTENTS.md). Cite the individual paper and the original problem source. For computations, include the commit you checked. For the collection, use [CITATION.cff](CITATION.cff).

[Report a proof gap or suggest a problem](https://github.com/qqhgdkktu/mathematical-proofs/issues) · [Publication rules](AGENTS.md) · [History](HISTORY.md)
