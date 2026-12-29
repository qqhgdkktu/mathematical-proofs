# Mathematical Proofs · Research branch

[Return to the published catalogue](https://github.com/qqhgdkktu/mathematical-proofs)

Preprints by [Mikita Aharodni](https://mikitaaharodni.com/research/), curated with **OpenAI Codex**. Each problem page links the original question to a written argument, computational checks and the precise scope of formal verification in Lean 4. These preprints are unrefereed.

[Research catalogue](CONTENTS.md) · [English papers](#english-papers) · [Verification guide](docs/verification.md) · [Research in progress](#research-in-progress) · [CSL-JSON](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/papers.json)

## Results

| Problem | Result and scope | Verification |
| --- | --- | --- |
| [SubsetConnectivity and phylogenetic star covers](tasks/tree-covers/) | The [proposed proof](tasks/tree-covers/proof/proof.md) gives a minimum of **c(n) = n − 2** spanning trees for n ≥ 4. Every nonempty vertex subset must induce a connected subgraph in at least one tree. For shortest cherry-picking sequences, see [Kollmann, Murakami and Suzuki, §7](https://arxiv.org/abs/2608.19916v2). | 🟡 [Partial Lean proof](tasks/tree-covers/lean/) · [Finite check of c(9) = 7](tasks/tree-covers/checks/independent.md) |
| [Qubit depolarizing channel capacity (C11)](tasks/depolarizing-threshold/) | For three uses and arbitrary complex inputs, the [quadratic test](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) has threshold **q₃ ≈ 0.22139222157712458** in total Pauli error probability. The general quantum capacity threshold remains open. [Open Quantum Problems C11](https://openquantumproblems.com/p/C11) | 🟢 [Partial Lean proof](tasks/depolarizing-threshold/README.md#lean-statements-and-scope) · [Computer-assisted proof](tasks/depolarizing-threshold/COVER-AUDIT.md) |
| [Rational Diophantine septuples (FrontierMath)](tasks/diophantine-septuple/) | The [Konavle equations](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) yield **32 rational affine solutions**, all degenerate. The [extension papers](tasks/diophantine-septuple/unbounded/extensions.pdf) exclude **66 fixed sextuples** at all heights. The [quadratic height argument](tasks/diophantine-septuple/quadratic3457/quadratic.pdf) covers S3457, the last of the 67 rows, and four more examples. [Dujella’s general D(1)-septuple problem](https://dujella.github.io/pdf/open2.pdf#page=9) remains open. | 🟢 [Partial Lean proofs](tasks/diophantine-septuple/formal/) · [SageMath and other checks](tasks/diophantine-septuple/AUDIT.md) |

## Research in progress

The [research branch](https://github.com/qqhgdkktu/mathematical-proofs/tree/research) holds working papers and candidate arguments.

- **[Rainbow bicliques, Erdős 811](tasks/erdos-tuza-rainbow-k24/).** Balanced eight-colorings sufficiently close to a partition into at most fifteen twin classes contain a positive density of rainbow K₂,₄ copies. Two finite checks support the proof. The unrestricted case remains open.
- **[Translation groups of finite models](tasks/equational-20911/).** If E20911 has a nontrivial finite model, the right translations of a smallest one must generate an almost simple group. For E25087 exchange left and right. Finite existence remains open. [Blueprint PR](https://github.com/teorth/equational_theories/pull/1560)
- **[Cube dissections, Erdős 769](tasks/erdos-769/).** A local classification gives 92 realizable inventories across three sections of cost at most 47 with unused volume. The global 47-piece exclusion is outside this audit. [Review PR](https://github.com/Ivaj1/erdos-769-cube-dissection/pull/1)
- **[Tree balance](tasks/tree-balance/).** A fixed-excess count, a starting-exponent refinement of the [earlier dyadic result](https://github.com/vltanh/phylogenetics-open-questions/blob/b8a8db48d67b7c5d78af957a56ead8d14f898edc/answers/packages/knuver2026.1-extremal-shape-count/docs/paper.tex#L157-L175), and an exact joint distribution algorithm for unordered binary shapes.
- **[Brinkmann pp-waves](tasks/brinkmann-pp-waves/).** A worked example checks tidal curvature, the Ricci tensor and exact geodesics with SymPy. This is an implementation of established physics.
- **[Strong edge coloring](tasks/erdos-nesetril/).** At [Ore-degree eight](tasks/erdos-nesetril/ORE-EIGHT.md) a candidate sharp bound gives 20 colors for finite loopless multigraphs. In degree five a [candidate proof](tasks/erdos-nesetril/LAYERS.md) gives 29 colors on any 61 selected edges, or on the whole graph with at most 42 high edges. A second argument gives nine upper bounds for degrees 7–15. [Research PR #2958](https://github.com/1337isnot1337/solved-conjectures/pull/2958) is open for review.
- **[Majority choice in digraphs](tasks/majority-three-coloring/).** Minimum outdegree 73 suffices through order 4,874, even for lists of three colors. [Degree 73 at arbitrary order](tasks/majority-three-coloring/OVERLAP.md) covers a common palette under intersection or grouping conditions. The unrestricted 73-regular question remains open.
- **Order-four ratios in rational Diophantine quadruples.** A [comparison of two Selmer groups](tasks/diophantine-septuple/prime-hypotenuse/prime-hypotenuse.pdf) and [rank calculations](tasks/diophantine-septuple/prime-hypotenuse/) exclude 1,012 prime cases. The [composite comparison](tasks/diophantine-septuple/composite-hypotenuses/) adds 714, giving 1,726 ratios excluded at all heights for quadruples with six nonzero radicands. The prime census and [appendix](tasks/diophantine-septuple/prime-hypotenuse/appendix/) give 189 distinct triples with three certified zero ranks, including 148 with four. The combined counts rise to 227 and 186 with the composite cases. Simultaneous rank zero occurs infinitely often under Schinzel and Sierpiński’s Hypothesis H. [An unconditional sieve bound](tasks/diophantine-septuple/prime-hypotenuse/prime-hypotenuse.pdf#page=19) gives all four ranks at most 50 for infinitely many prime hypotenuses.
- **[Wild number of complete graphs](tasks/wild-number/).** Three-point teams give sufficient conditions at orders 15, 21, 22, 27, 28, 33 and 34. All seven unrestricted cases remain open.
- **Triangular pairs with split prime factors.** For almost all primes in each of the classes 1 and 7 modulo 8, the proposed proof forces every third entry to be divisible by the square of the parameter. This excludes a fourth entry by the two-entry obstruction. The [height argument](tasks/triangular-split/height/) bounds the number of parameters admitting an extension and gives a computer-assisted exclusion for all 999 odd parameters from 3 to 1999. ⬜ No Lean formalization. [Divisibility argument and checks](tasks/triangular-split/)
- **Gyárfás–Lehel tree packing.** A proposed construction packs a caterpillar with paths of all smaller orders when the spine has at least two vertices and each carries at least one leaf. The general tree packing conjecture remains open. ⬜ No Lean formalization. [Argument and finite checks](tasks/gyarfas-lehel/)
- **Rational Diophantine sextuples in an elliptic orbit.** [The new calculations](tasks/diophantine-septuple/#elliptic-orbits-and-rank-jumps) exclude indices 13 and 15 and give nine necessary rank jumps. [The subsequent paper at index 17](https://rstation.ai/problems/diophantine_septuple/papers/242/v1) also rules out a nonzero extension. A [companion note](tasks/diophantine-septuple/genus-one/) reviews the earlier genus-one classification.
- **Rational Diophantine 7-tuples.** The [product triples and affine obstructions note](https://github.com/qqhgdkktu/mathematical-proofs/tree/research/tasks/diophantine-septuple/affine/) adds six fixed exclusions to the 66 above. The [S3457 study](https://github.com/qqhgdkktu/mathematical-proofs/tree/research/tasks/diophantine-septuple/torsion3457/) gives necessary conditions for a seventh entry. A [further descent](https://github.com/qqhgdkktu/mathematical-proofs/tree/research/tasks/diophantine-septuple/mixed3457/) finds a vanishing Cassels–Tate pairing and an eight-Selmer group of order 8192. For S3457 the [denominator sieve](tasks/diophantine-septuple/density3457/) leaves only primes at least 47,947. The [fixed-triple paper](tasks/diophantine-septuple/fixed-triple/) strengthens the size bounds for S3457 and proves a conditional finiteness statement. The [global pairing at the next step](tasks/diophantine-septuple/global3457/) also vanishes. The 16-Selmer group has order 65,536. The rank remains between one and three. [Open question](https://github.com/qqhgdkktu/mathematical-proofs/issues/1)

- **Degree-512 fields for S3457.** The [field equations and norm tests](tasks/diophantine-septuple/upper3457/) give a criterion using thirteen fields. The proposed products pass at 701 finite places and at infinity but fail at 5167. The [finite obstruction](tasks/diophantine-septuple/upper3457/fields.pdf#page=7) excludes every recombination of the 408 elements tested. The next global pairing is unknown.
- **Local signs and quadratic divisors for S3457.** [Eight local tests](tasks/diophantine-septuple/sign3457/) select orbit 87 among the 256 candidates in the relative descent. A [descent on the two conjugate points](tasks/diophantine-septuple/point3457/) excludes the seven remaining field and class pairs through absolute squarefree radicand ten billion. The [norm factors](tasks/diophantine-septuple/fibres3457/) are an intermediate step towards the next Cassels–Tate pairing. The extension problem remains open.

## English papers

Each title opens the PDF. The TeX links give the source as plain text. The [catalogue](CONTENTS.md) links to the original questions, Russian editions and verification records.

### Graph theory and quantum information

| Paper | Source |
| --- | --- |
| [The Minimum Number of Trees Covering Every Vertex Subset](tasks/tree-covers/docs/tree-covers-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/tree-covers/docs/tree-covers-en.tex) |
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

The [research bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/papers.json) includes the following working papers.

| Paper | Source |
| --- | --- |
| [Two-descent for rational Diophantine quadruples with a prime hypotenuse](tasks/diophantine-septuple/prime-hypotenuse/prime-hypotenuse.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/prime-hypotenuse/prime-hypotenuse.tex) |
| [Selmer comparison at composite hypotenuses and an obstruction at order four](tasks/diophantine-septuple/composite-hypotenuses/composite.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/composite-hypotenuses/composite.tex) |
| [Quadratic height obstructions for five rational Diophantine sextuples](tasks/diophantine-septuple/quadratic3457/quadratic.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/quadratic3457/quadratic.tex) |
| [Octic norm classes for the Diophantine sextuple S3457](tasks/diophantine-septuple/ideals3457/ideals.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/ideals3457/ideals.tex) |
| [Successive norm lifts for S3457 by prescribed prime ideals](tasks/diophantine-septuple/ray3457/ray.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/ray3457/ray.tex) |
| [Torsion and elliptic orbits for the rational Diophantine sextuple S3457](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/torsion3457/orbits.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/torsion3457/orbits.tex) |
| [An eight-descent on the genus-two Jacobian of S3457](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/mixed3457/mixed.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/mixed3457/mixed.tex) |
| [Denominator primes in a family of rational Diophantine sextuples](tasks/diophantine-septuple/density3457/density.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/density3457/density.tex) |
| [Rational Diophantine septuples through a fixed triple](tasks/diophantine-septuple/fixed-triple/triple.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/fixed-triple/triple.tex) |
| [Explicit norm lifts in seven degree-32 fields for the Diophantine sextuple S3457](tasks/diophantine-septuple/tower3457/norms.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/tower3457/norms.tex) |
| [A global Cassels–Tate pairing and the 16-Selmer group of the Jacobian attached to S3457](tasks/diophantine-septuple/global3457/pairing.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/global3457/pairing.tex) |
| [Relative covers and a norm obstruction for the next descent on S3457](tasks/diophantine-septuple/lift3457/lift.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/lift3457/lift.tex) |
| [Quadratic fields of rational divisor classes on the S3457 Jacobian](tasks/diophantine-septuple/divisor3457/fields.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/divisor3457/fields.tex) |
| [Local signs and quadratic divisors for the Diophantine sextuple S3457](tasks/diophantine-septuple/sign3457/signals.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/sign3457/signals.tex) |
| [Degree-512 fields and norm equations for the Diophantine sextuple S3457](tasks/diophantine-septuple/upper3457/fields.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/upper3457/fields.tex) |

## Citation and review

The [CSL-JSON bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/papers.json) gives the author, date, abstract and direct PDF link for each English paper. Cite the individual paper and the original problem source. For computations, include the commit you checked. For the collection, use [CITATION.cff](CITATION.cff).

[Report a proof gap or suggest a problem](https://github.com/qqhgdkktu/mathematical-proofs/issues) · [Publication rules](AGENTS.md) · [History](HISTORY.md)
