# Mathematical Proofs

Preprints by [Mikita Aharodni](https://mikitaaharodni.com/research/), curated with **OpenAI Codex**. Each problem page links the original question to a written argument, computational checks and the precise scope of formal verification in Lean 4. These preprints are unrefereed.

[Research catalogue](CONTENTS.md) · [English papers](#english-papers) · [Verification guide](docs/verification.md) · [Research in progress](#research-in-progress) · [CSL-JSON](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/papers.json)

## Results

| Problem | Result and scope | Verification |
| --- | --- | --- |
| [SubsetConnectivity and phylogenetic star covers](tasks/tree-covers/) | The [proposed proof](tasks/tree-covers/proof/proof.md) gives a minimum of **c(n) = n − 2** spanning trees for n ≥ 4. Every nonempty vertex subset must induce a connected subgraph in at least one tree. For shortest cherry-picking sequences, see [Kollmann, Murakami and Suzuki, §7](https://arxiv.org/abs/2608.19916v2). | 🟡 [Partial Lean proof](tasks/tree-covers/lean/) · [Finite check of c(9) = 7](tasks/tree-covers/checks/independent.md) |
| [Qubit depolarizing channel capacity (C11)](tasks/depolarizing-threshold/) | For [at most three basis words on 3–8 qubits](tasks/depolarizing-threshold/reports/three-words-en.pdf), the sharp quadratic threshold is qW ≈ 0.2213899495612. The quadratic test has **q₄ = q₃ ≈ 0.22139222157712458** for arbitrary complex inputs and **[q₃ ≤ q₅ < 0.221493956](tasks/depolarizing-threshold/audit/update-20261226/)**. For [all overlapping one- and two-site operator terms](tasks/depolarizing-threshold/audit/degree-two/PROOF.md) on five qubits the threshold is exactly 3(1 − 1/√2)/4. The [Dicke result](tasks/depolarizing-threshold/reports/dicke-blocks-en.pdf) gives positive coherent information at q ≤ 0.2085 for all integer M ≥ 4.2 × 10¹³⁹. The [capacity threshold](https://openquantumproblems.com/p/C11) remains open. | [Degree-two checks](tasks/depolarizing-threshold/audit/degree-two/logs/replay.log) · [Pauli weights](tasks/depolarizing-threshold/audit/pauli-weights/) · [Five-use bound](tasks/depolarizing-threshold/audit/update-20261226/logs/exact.log) · [Earlier bounds](tasks/depolarizing-threshold/BLOCK-AUDIT.md) · [Earlier Lean coverage](tasks/depolarizing-threshold/README.md#lean-statements-and-scope) · [Dicke checks](tasks/depolarizing-threshold/DICKE-AUDIT.md) |
| [Rational Diophantine septuples (FrontierMath)](tasks/diophantine-septuple/) | The [Konavle equations](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) yield **32 rational affine solutions**, all degenerate. The [extension papers](tasks/diophantine-septuple/unbounded/extensions.pdf) exclude **66 fixed sextuples** at all heights. S3457 and [Dujella’s general D(1)-septuple problem](https://dujella.github.io/pdf/open2.pdf#page=9) remain open. | 🟢 [Partial Lean proofs](tasks/diophantine-septuple/formal/) · [SageMath and other checks](tasks/diophantine-septuple/AUDIT.md) |

## Research in progress

The following notes give partial results. The [research branch](https://github.com/qqhgdkktu/mathematical-proofs/tree/research) tracks work in progress.

- **Triangular pairs with split prime factors.** For almost all primes in each of the classes 1 and 7 modulo 8, the proposed proof forces every third entry to be divisible by the square of the parameter. This excludes a fourth entry by the two-entry obstruction. ⬜ Written argument and exact examples. [Proof and checks](tasks/triangular-split/)
- **Gyárfás–Lehel tree packing.** A proposed construction packs a caterpillar with paths of all smaller orders when the spine has at least two vertices and each carries at least one leaf. The general tree packing conjecture remains open. ⬜ No Lean formalization. [Argument and finite checks](tasks/gyarfas-lehel/)
- **Tests for a seventh entry.** For any fixed rational Diophantine sextuple, only finitely many candidates pass [more than 114 of 210 groups of square tests](tasks/diophantine-septuple/cross/cross.pdf). Infinitely many pass exactly 114 while failing every new pair. [Seven marked covers](tasks/diophantine-septuple/joint/) recover all 21 conditions. [Twenty-one genus-two curves](tasks/diophantine-septuple/above114/) cover the candidates above the threshold. A separate [height bound](tasks/diophantine-septuple/height-gap/) concerns three specific sextuples.
- **Seventeen further sextuple exclusions.** The [preprint and verification package](tasks/diophantine-septuple/p253-audit/) audit 23 exclusions in rStation 253 and prove 17 further cases. The result accounts for 40 of 72 selected sextuples.
- [Prime divisors and the seventh element of a rational Diophantine tuple](tasks/diophantine-septuple/prime-signs/) · 22 December 2026 · Unrefereed preprint. For 443 specified sextuples a seventh element requires at least six distinct primes in its reduced numerator. The general question remains open.
- **Interior pairs.** In any rational Diophantine septuple at least 53 of the 210 choices of a triple and a complementary pair give genus-five curves with rational points. The [order criterion](tasks/diophantine-septuple/interior-pairs/interior-pairs.pdf) leaves the parameter unbounded. [Lean checks](tasks/diophantine-septuple/interior-pairs/Orders.lean) cover the four counts. For any extension of one of [4,388 tabulated sextuples](tasks/diophantine-septuple/interior-catalogue/), all interior markings give genus five, hence at least 63 do.
- **Six complementary pairs.** The [addendum](tasks/diophantine-septuple/six-pairs/six-pairs.pdf) to [rStation 255](https://rstation.ai/problems/diophantine_septuple/papers/255/v1) uses the two extremes and one interior entry to give a genus-five construction for every pair of the other four. The [inequality](tasks/diophantine-septuple/six-pairs/SixPairs.lean) is checked in Lean. The existence of a rational Diophantine septuple remains open.
- **Two extensions of a quadruple.** The [N5 preprint](tasks/diophantine-septuple/n5/n5.pdf) classifies all 60 marked regularity cases. Four admit nonzero pairs, each unique up to order. The [checks](tasks/diophantine-septuple/n5/) include an independent SageMath implementation. The seventh-entry problem for the fixed sextuple remains open.
- **Rational Diophantine 7-tuples.** The [product triples and affine obstructions note](tasks/diophantine-septuple/affine/) adds six fixed exclusions to the 66 above. The [S3457 study](tasks/diophantine-septuple/torsion3457/) gives necessary conditions for a seventh entry. A [further descent](tasks/diophantine-septuple/mixed3457/) finds a vanishing Cassels–Tate pairing and an eight-Selmer group of order 8192. [Open question](https://github.com/qqhgdkktu/mathematical-proofs/issues/1)

## English papers

Titles link to the papers in PDF or Markdown. The TeX links give the source as plain text. The [catalogue](CONTENTS.md) links to the original questions, Russian editions and verification records.

### Graph theory and quantum information

| Paper | Source |
| --- | --- |
| [The Minimum Number of Trees Covering Every Vertex Subset](tasks/tree-covers/docs/tree-covers-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/tree-covers/docs/tree-covers-en.tex) |
| [Removing stabilizer factors from the quadratic test for the qubit depolarizing channel](tasks/depolarizing-threshold/paper/stabilizer-factors.md) | [rStation](https://rstation.ai/problems/math/papers/169) · [Verification](tasks/depolarizing-threshold/audit/stabilizer-factors/) |
| [Four Uses Preserve the Three-Use Quadratic Threshold of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/four-use-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/c268abe36d5336cd2186235effcff7c68a957a21/tasks/depolarizing-threshold/paper/four-use.tex) · [Verification](tasks/depolarizing-threshold/BLOCK-AUDIT.md) |
| [A Five-Use Bound for the Qubit Depolarizing Channel and Tests on Six Uses](tasks/depolarizing-threshold/reports/five-use-en.pdf) · [Updated bound and local estimates](tasks/depolarizing-threshold/audit/update-20261219/) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/c268abe36d5336cd2186235effcff7c68a957a21/tasks/depolarizing-threshold/paper/five-use.tex) · [Verification](tasks/depolarizing-threshold/BLOCK-AUDIT.md) |
| [Shorter Dicke Blocks for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/dicke-blocks-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/dicke.tex) · [Opening section](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/dicke-results.tex) |
| [The Exact Three-Use Quadratic Threshold for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/unrestricted.tex) |
| [The Parity Threshold for Three Uses of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/three-use-parity-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/parity.tex) |
| [Positivity of the Quantum Capacity of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/depolarizing-threshold-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/preprint.tex) |

<details>
<summary><strong>Rational Diophantine septuples · Konavle and rank obstructions</strong></summary>

| Paper | Source |
| --- | --- |
| [Rational points on the Konavle curve of almost Diophantine septuples](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/konavle/konavle-exclusion.tex) |
| [Division by Powers of Two on Four Konavle Covers](tasks/diophantine-septuple/report/konavle.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/konavle.tex) |
| [A quartic with unit leading coefficient on the Konavle cover 561](tasks/diophantine-septuple/case561/konavle-561.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case561/konavle-561.tex) |
| [A local–global obstruction on the Konavle cover 769](tasks/diophantine-septuple/case769/konavle-769.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case769/konavle-769.tex) |
| [Three failures of the Hasse principle on the Konavle cover 4096](tasks/diophantine-septuple/case4096/konavle-4096.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case4096/konavle-4096.tex) |
| [Height Bounds and Rank Obstructions for Rational Diophantine Septuples](tasks/diophantine-septuple/report/diophantine-septuple-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/diophantine-septuple-en.tex) |
| [A Dense Family of Forbidden Ratios for Rational Diophantine Quadruples](tasks/diophantine-septuple/report/prime-ratios.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/prime-ratios.tex) |

</details>

<details>
<summary><strong>Rational Diophantine septuples · Regular quintuples and extensions</strong></summary>

| Paper | Source |
| --- | --- |
| [An Antipodal Quintuple and Restrictions on Rational Diophantine Septuples](tasks/diophantine-septuple/general/antipodal.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/general/antipodal.tex) |
| [Four-Cycles and Irregular Extensions in Rational Diophantine Septuples](tasks/diophantine-septuple/irregular/four-cycles.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/irregular/four-cycles.tex) |
| [Regular Quintuples in Rational Diophantine Septuples](tasks/diophantine-septuple/theta/regular-quintuples.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/theta/regular-quintuples.tex) |
| [A 3-Adic Obstruction to Heptagonal Diophantine Septuples](tasks/diophantine-septuple/heptagon/heptagon.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/heptagon/heptagon.tex) |
| [A Common Triple in Rational Diophantine Septuples](tasks/diophantine-septuple/core/core.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/core/core.tex) |
| [A Numerator Bound for a Seventh Rational Diophantine Entry](tasks/diophantine-septuple/last-pair/last-pair.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/last-pair/last-pair.tex) |
| [Local and global obstructions to extending rational Diophantine sextuples](tasks/diophantine-septuple/unbounded/extensions.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/unbounded/extensions.tex) |
| [A divisibility condition on the Jacobian of a rational Diophantine sextuple](tasks/diophantine-septuple/rank3457/descent.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/rank3457/descent.tex) |

</details>

### Working papers

| Paper | Source |
| --- | --- |
| [Seven midpoint covers for a rational Diophantine septuple](tasks/diophantine-septuple/joint/joint.pdf) | [TeX](tasks/diophantine-septuple/joint/joint.tex) · [Verification](tasks/diophantine-septuple/joint/) |
| [Pair coverage and positive rank in the Diophantine septuple problem](tasks/diophantine-septuple/cross/cross.pdf) | [TeX](tasks/diophantine-septuple/cross/cross.tex) · [Verification](tasks/diophantine-septuple/cross/) |
| [Genus-two covers above the 114 threshold in the rational Diophantine septuple problem](tasks/diophantine-septuple/above114/above114.pdf) | [TeX](tasks/diophantine-septuple/above114/above114.tex) · [Verification](tasks/diophantine-septuple/above114/) |
| [A height gap for extensions of three rational Diophantine sextuples](tasks/diophantine-septuple/height-gap/height-gap.pdf) | [TeX](tasks/diophantine-septuple/height-gap/height-gap.tex) · [Verification](tasks/diophantine-septuple/height-gap/) |
| [Two genus-two quotients and the extension of rational Diophantine sextuples](tasks/diophantine-septuple/p253-audit/paired-heights.pdf) | [TeX](tasks/diophantine-septuple/p253-audit/paired-heights.tex) · [Verification](tasks/diophantine-septuple/p253-audit/) |
| [Prime divisors and the seventh element of a rational Diophantine tuple](tasks/diophantine-septuple/prime-signs/prime-signs.pdf) | [TeX](tasks/diophantine-septuple/prime-signs/prime-signs.tex) · [Verification](tasks/diophantine-septuple/prime-signs/) |
| [Interior pairs in rational Diophantine septuples](tasks/diophantine-septuple/interior-pairs/interior-pairs.pdf) | [TeX](tasks/diophantine-septuple/interior-pairs/interior-pairs.tex) · [Verification](tasks/diophantine-septuple/interior-pairs/) |
| [An extremal triple for all six pairs in a rational Diophantine septuple](tasks/diophantine-septuple/six-pairs/six-pairs.pdf) | [TeX](tasks/diophantine-septuple/six-pairs/six-pairs.tex) · [Verification](tasks/diophantine-septuple/six-pairs/) |
| [Two extensions of a quadruple and a fully irregular Diophantine sextuple](tasks/diophantine-septuple/n5/n5.pdf) | [TeX](tasks/diophantine-septuple/n5/n5.tex) · [Verification](tasks/diophantine-septuple/n5/) |
| [Torsion and elliptic orbits for the rational Diophantine sextuple S3457](tasks/diophantine-septuple/torsion3457/orbits.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/torsion3457/orbits.tex) |
| [An eight-descent on the genus-two Jacobian of S3457](tasks/diophantine-septuple/mixed3457/mixed.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/mixed3457/mixed.tex) |

## Citation and review

The [CSL-JSON bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/papers.json) gives the author, date, abstract and direct PDF link for each English paper. Cite the individual paper and the original problem source. For computations, include the commit you checked. For the collection, use [CITATION.cff](CITATION.cff).

[Report a proof gap or suggest a problem](https://github.com/qqhgdkktu/mathematical-proofs/issues) · [Publication rules](AGENTS.md) · [History](HISTORY.md)
