# What is the exact quantum capacity threshold of the qubit depolarizing channel?

**Three restrictions at arbitrary length.** At q ≥ 0.243070, independent permutation averaging on blocks of at least two qubits gives an [antidegradable channel](reports/broadcast-en.pdf). A [restriction on a single logical measurement](reports/readout-en.pdf) or a [product-basis condition on the encoded average](reports/shared-en.pdf) also yields fidelity bounds uniform in length. The three preprints establish partial results. The unrestricted problem remains open. All three include extensive AI assistance and have no independent human review or Lean formalization.

**For the quadratic test, q₃ = q₄ ≈ 0.22139222157712458 and q₃ ≤ q₅ < 0.221493956.** These bounds allow arbitrary complex inputs and operators. The [26 December note](audit/update-20261226/) gives the latest bound. The [19 December note](audit/update-20261219/) narrows the five-use interval and quantifies the loss near known equality states. Whether five or six uses improve the test is open. The unrestricted quantum capacity threshold q∗ remains open.

**Five basis words on five qubits.** The [29 December preprint](reports/five-words-en.pdf) establishes q₃ as the sharp quadratic threshold on inputs with at most five nonzero coefficients in one product of local orthonormal bases. A strict improvement would require at least six such coefficients in every basis of this kind. The [certificate package](audit/five-words/) covers all complex amplitudes and output operators. This computer-assisted preprint has no external peer review or Lean formalization. Unrestricted q₅ remains open.

**Four basis words on five qubits.** The [27 December preprint](reports/four-words-en.pdf) proves that the quadratic threshold in this class is exactly q₃. An improvement at five uses would require at least five nonzero coefficients in every product of local orthonormal bases. The [integer checks](audit/four-words/) cover arbitrary complex phases and all output operators. This is a computer-assisted preprint without external peer review or Lean formalization.

**Three basis words.** For 3–8 uses, [Goel’s W-state value](https://hexagonmath.org/pdf/2612.01781v1#page=19) is optimal for the quadratic test on inputs supported on at most three words in one tensor product of local orthonormal bases. The [preprint](reports/three-words-en.pdf) proves 0.22138994956120 < qW < 0.22138994956121 for this class with arbitrary complex amplitudes and output matrices. At q₃, four words are necessary and sufficient for nonscalar equality. The [longer Russian note](reports/three-words-ru.pdf) also treats two words at every length, a five-use rank obstruction and 144 six-use inputs. [Reproduction and scope](../../docs/verification.md#three-basis-words). OpenAI Codex contributed to proofs, code, testing and writing. No external review or Lean formalization of this update.

**Mikita Aharodni** · Updated 29 December 2026 · Research notes for technical review · [По-русски](#по-русски)

Here q is the total probability of a nonidentity Pauli error. For the unassisted quantum capacity of the memoryless qubit depolarizing (depolarising) channel, the bounds are **0.22139222157712458061741315580171 < q∗ ≤ 1/4** conditional on the transfer for the lower bound. That implication relies on [Dave Goel, §§2–3](https://github.com/david44hello/paper_depolarizing-capacity-quadratic-criterion/blob/a2293a937630467c832501e0b6d46089a644467e/paper_S013_v1.04.tex#L240-L335) and [Yi Yu, Lemma 1](https://zenodo.org/records/25136214). At 25% the capacity is zero by the cloning converse. The gap is the unresolved part of [Open Quantum Problems C11](https://openquantumproblems.com/p/C11).

The proof for three uses is independent of the Gaussian transfer. It is a computer-assisted mathematical argument with two finite calculations and a partial Lean 4 formalization. No external peer review is claimed.

| Research note | English | Русский | Verification |
|---|---|---|---|
| 29 Dec · [Permutation-averaged blocks](paper/broadcast-en.tex) | [PDF](reports/broadcast-en.pdf) | [PDF на русском](reports/broadcast-ru.pdf) · [TeX](paper/broadcast-ru.tex) | [Checks](audit/broadcast/) · [Log](audit/broadcast/verification.log) |
| 29 Dec · [Restrictions on decoder measurements](paper/readout-en.tex) | [PDF](reports/readout-en.pdf) | [PDF на русском](reports/readout-ru.pdf) · [TeX](paper/readout-ru.tex) | [Checks](audit/readout/) · [Log](audit/readout/verification.log) |
| 29 Dec · [Common linear lifts](paper/shared-en.tex) | [PDF](reports/shared-en.pdf) | [PDF на русском](reports/shared-ru.pdf) · [TeX](paper/shared-ru.tex) | [Checks](audit/shared/) · [Log](audit/shared/verification.log) |
| 29 Dec · [Five basis words on five qubits](paper/five-words.tex) | [PDF](reports/five-words-en.pdf) | [PDF на русском](reports/five-words-ru.pdf) | [Replay and audit](audit/five-words/) · [Pair lemma](audit/five-words/pair/verify.py) |
| 27 Dec · [Four basis words on five qubits](paper/four-words.tex) | [PDF](reports/four-words-en.pdf) | [Доказательство и запуск](audit/four-words/) | [Exact checks](audit/four-words/verify.py) · [Audit](audit/four-words/audit.py) |
| 26 Dec · [Sharp three-word thresholds](paper/three-words.tex) | [PDF](reports/three-words-en.pdf) | [Extended Russian PDF](reports/three-words-ru.pdf) · [Proof](audit/three-words/) | [Checks](audit/three-words/replay.py) |
| 26 Dec · Five local filters and an improved upper bound | [Summary](#five-local-filters) | [Russian PDF](reports/c11-filters-ru.pdf) · [Proof](audit/update-20261226/) | [Checks](audit/update-20261226/replay.py) |
| 23 Dec, revised 26 Dec · Exact degree-two threshold on five qubits | [Proof](audit/degree-two/PROOF.md) | [Russian PDF](reports/c11-degree-two-ru.pdf) · [Details](audit/degree-two/) | [Checks](audit/degree-two/logs/replay.log) |
| 23 Dec · Three necessary Pauli weights | [Summary](#operator-weights) | [Russian PDF](reports/c11-pauli-weights-ru.pdf) · [Details](audit/pauli-weights/) | [Checks](audit/pauli-weights/logs/) |
| 23 Dec · All 15 cuts and the five-use upper bound | [Summary](#uniform-radii) | [Russian PDF](reports/c11-radius-ru.pdf) · [Proof](audit/update-20261223/) | [Checks](audit/update-20261223/logs/) |
| 23 Dec · Product inputs and multiple critical triples | [Summary](#uniform-radii) | [Russian PDF](reports/c11-products-ru.pdf) · [Proof](audit/update-20261223/basis/) | [Checks](audit/update-20261223/basis/logs/) |
| 22 Dec · Five-use variance and stability of two triples | [Summary](#local-stability) | [Russian PDF](reports/c11-branches-ru.pdf) · [Proof](audit/update-20261222/) | [Checks](audit/update-20261222/logs/) |
| 21 Dec · Quadratic thresholds for four and five uses | [PDF](reports/c11-quadratic-thresholds.pdf) | [TeX](audit/update-20261221/main.tex) | [Code](audit/update-20261221/anc/) |
| 20 Dec · Five uses and exclusion of equality neighbourhoods | [Summary](#five-use-certificate) | [Доказательство](audit/update-20261220/README.md) · [HTML](audit/update-20261220/note.html) | [Replay log](audit/update-20261220/logs/replay.txt) |
| 19 Dec · [Five-use bound and local stability on five and six uses](audit/update-20261219/) | [Results and checks](audit/update-20261219/) | [PDF](reports/local-bounds-ru.pdf) · [HTML](audit/update-20261219/note.html) | [Reproduction](audit/update-20261219/#reproduction) |
| 17 Dec · [Removing stabilizer factors from the quadratic test for the qubit depolarizing channel](paper/stabilizer-factors.md) | [rStation 169](https://rstation.ai/problems/math/papers/169) | [Обзор](#по-русски) | [Replay](audit/stabilizer-factors/) |
| 16 Dec · [Five uses and a sharp bound for one logical qubit](audit/update-20261216/) | [Supplement](audit/update-20261216/) | [Метод](audit/update-20261216/methods/README.md) | [Reproduction](audit/update-20261216/#reproduce-the-results) |
| 16 Dec · [Four Uses Preserve the Three-Use Quadratic Threshold of the Qubit Depolarizing Channel](paper/four-use.tex) | [PDF](reports/four-use-en.pdf) | [Обзор](#по-русски) | [Proof checks](BLOCK-AUDIT.md) |
| 16 Dec · [A Five-Use Bound for the Qubit Depolarizing Channel and Tests on Six Uses](paper/five-use.tex) | [PDF](reports/five-use-en.pdf) | [Обзор](#по-русски) | [Proof checks](BLOCK-AUDIT.md) |
| 15 Dec · [Shorter Dicke Blocks for the Qubit Depolarizing Channel](paper/dicke.tex) | [PDF](reports/dicke-blocks-en.pdf) | [PDF](reports/dicke-blocks.pdf) · [Word](reports/dicke-blocks.docx?raw=true) | [Audit](DICKE-AUDIT.md) · [Lean](formal/Dicke.lean) · [ZIP](reports/dicke-blocks-reproducible.zip?raw=true) |
| 14 Dec · [The Exact Three-Use Quadratic Threshold for the Qubit Depolarizing Channel](paper/unrestricted.tex) | [PDF](reports/three-use-threshold-en.pdf) | [PDF](reports/three-use-threshold.pdf) · [Word](reports/three-use-threshold.docx?raw=true) | [Lean](formal/Cover.lean) · [Audit](COVER-AUDIT.md) |
| 14 Dec · [The Parity Threshold for Three Uses of the Qubit Depolarizing Channel](paper/parity.tex) | [PDF](reports/three-use-parity-en.pdf) | [PDF](reports/three-use-parity.pdf) · [Word](reports/three-use-parity.docx?raw=true) | [Lean](formal/Transition.lean) · [Audit](PARITY-AUDIT.md) |
| 12 Dec · [Positivity of the Quantum Capacity of the Qubit Depolarizing Channel](paper/preprint.tex) | [PDF](reports/depolarizing-threshold-en.pdf) | [PDF](reports/depolarizing-threshold.pdf) · [Word](reports/depolarizing-threshold.docx?raw=true) | [Spectral proof](notes/spectrum.md) · [Audit](AUDIT.md) |

[Technical appendices in Russian](reports/appendices-ru.pdf) · [LaTeX](paper/appendices-ru.tex) · [Appendix checks](audit/appendices/README.md)

[Reproduce the results](#reproduction) · [Source and document builds](paper/README.md) · [Lean statements](#lean-statements-and-scope) · [Citations](CITATION.bib)

## Problem and normalization

A single use applies a random Pauli operator. The probability of any nonidentity error is $`q`$, so each of $`X,Y,Z`$ occurs with probability $`q/3`$. Neither a side channel nor prior shared entanglement is available. The [PubPhys formulation](https://pubphys.com/problems/qi-quantum-shannon-theory-depolarizing-capacity-threshold) uses $`p`$ for our $`q`$.

```math
D_q(\rho)=(1-q)\rho+\frac q3(X\rho X+Y\rho Y+Z\rho Z)
         = t\rho+(1-t)I/2,\qquad t=1-4q/3.
```

```math
q_*=\sup\{q\in[0,3/4]:Q(D_q)>0\}.
```

In plain terms, how much independent noise can quantum error correction tolerate while still transmitting at a positive rate? At $`q=1/4`$ two receivers can have identical marginal channels. A successful quantum decoder for both would violate the no-cloning bound. For $`q<1/4`$ this obstruction disappears. Its disappearance does not supply a code. A positive coherent-information witness answers the question on only one side. Positivity at a finite length persists in a neighborhood by continuity. Postprocessing supplies all smaller noise levels. The full Pauli parameter also permits q between 3/4 and 1. This remaining segment is entanglement breaking. At q = 1, measuring a uniformly random Pauli axis and preparing the opposite eigenstate gives multiplier −1/3. Convex mixing with the completely mixed output at q = 3/4 covers the segment.

| Parameter | Meaning | At the zero-capacity upper bound |
|---|---|---:|
| $`q`$ | Total nonidentity probability | $`1/4`$ |
| $`q/3`$ | Probability of each Pauli error | $`1/12`$ |
| $`1-t`$ | Weight of replacement by the maximally mixed state | $`1/3`$ |
| $`t`$ | Bloch-vector shrinkage | $`2/3`$ |

## From three uses to six

The [four-use argument](reports/four-use-en.pdf) handles an exact zero by identifying 21 directions in the kernel of a correction map. An interval estimate controls the correction on the complement. This rules out a four-use improvement to the quadratic test.

The [original five-use preprint](reports/five-use-en.pdf) uses stationarity in both the vector and the operator. It gives a reduction to a five-dimensional Hermitian matrix and covers cyclic families with arbitrary complex amplitudes in the specified sectors. The table lists successive certified upper bounds.

| Upper endpoint for q₅ | Source | Check from this directory |
| --- | --- | --- |
| 0.221702 | [16 December preprint](reports/five-use-en.pdf) | `python -B audit/blocks/check.py upper` |
| 0.221570 | [16 December supplement](audit/update-20261216/) | `python -B audit/update-20261216/methods/replay.py hashes upper` |
| 0.221557 | [19 December note](audit/update-20261219/) | `python -B audit/update-20261219/check.py hashes upper` |
| 0.221508 | [20 December note](audit/update-20261220/) | `python -B audit/update-20261220/check.py --mode exact` |
| 0.221494076 | [22 December note](audit/update-20261222/) | `python -B audit/update-20261222/five/check.py` and the variance comparison |
| 0.221494056 | [23 December, product estimates](audit/update-20261223/basis/) | `python -B audit/update-20261223/replay.py basis` and the variance comparison |
| 0.22149396 | [23 December, direct certificate](audit/update-20261223/) | `python -B audit/update-20261223/replay.py five` |
| 0.221493956 | [26 December, direct certificate](audit/update-20261226/) | `python -B audit/update-20261226/replay.py five` |

### Five local filters

For arbitrary complex inputs and operators, the new three-copy certificate gives **q₅ < 55373489/250000000**. This reduces the previous upper bound by 0.000000004. At q₃ the ratio of the squared norm of Φ(W)u to the expectation of Φ(W†W + WW†) is strictly below 0.50061262 for nonzero u and W. A violation requires a value above 1/2.

A separate determinant argument gives a necessary condition for q₅ > q₃. Fix one local rank-one projector on each site in advance. There must be a common boundary input with a one-dimensional kernel after removing scalars, and all five derivatives of the form along these filters must be nonzero there. A joint Gram bound controls their size but still allows all five to be nonzero.

At six uses the interval check rules out a violation on 68 stored rays for all operators. A sign reversal is possible with correlated Pauli errors having the same proper marginals as independent noise. This does not improve the independent channel threshold.

[Proof and data](audit/update-20261226/) · [Verification guide](../../docs/verification.md#five-local-filters-and-the-five-use-endpoint) · [Russian PDF](reports/c11-filters-ru.pdf). OpenAI Codex contributed extensively to the argument, programs, checks and text. This update has no Lean formalization or independent peer review.

### Operator weights

**Correction of 26 December.** Following [the C11 review](https://openquantumproblems.com/p/C11), the revised [pair check](audit/degree-two/rigidity.py) restores the triplet Gram factors. The stability constant is now 1/250000. The earlier 1/240000 is unproved.

The [degree-two proof](audit/degree-two/PROOF.md) allows unrestricted complex pure inputs on five qubits and all simultaneous one-site and two-site terms in the operator. The threshold is exactly q₁ = 3(1 − 1/√2)/4 ≈ 0.219669914110089. At q₁ a nonscalar operator gives equality for a given input if and only if that input factors across some bipartition. The proof bounds the contribution from every pair using the impurity of its input marginal.

The [Pauli weight note](audit/pauli-weights/) allows **every** operator weight. Subtract the scalar part and normalize the Hilbert–Schmidt norm to one. At q₃ every pair of input and nonscalar operator with a nonpositive quadratic form must have squared mass above 45% in weight one, 4.1% in weight two and 2.05% in weight three, simultaneously. The six-use tests in this note cover 144 fixed inputs only. The degree-two theorem supersedes the earlier numerical bracket in Section 4 of that note.

OpenAI Codex contributed to the proofs, search, code, verification and writing. Both research notes are available for technical review. Neither has external peer review or a Lean formalization. See the [verification commands](../../docs/verification.md#degree-two-and-necessary-pauli-weights).

### Uniform radii

At q₃ the [first note](reports/c11-products-ru.pdf) excludes a Euclidean neighbourhood of radius 1/1500 around a critical triple times any pure pair. It also treats products with several critical triples and gives local exclusions on six qubits across 2 + 4 and 3 + 3 cuts.

The [second note](reports/c11-radius-ru.pdf) covers **every pure product** on five qubits. A sufficient Euclidean radius after optimizing the global phase is **1.77 × 10⁻¹⁰** for all 15 bipartitions and **6.1 × 10⁻⁷** for the ten 2 + 3 cuts. The direct global certificate at 5537349/25000000 is independent of these local estimates.

Seven entangled inputs reproduce the averaged three-copy input moments of one equality state in a convex mixture. This obstructs strict separation by a linear functional of those moments alone. A separate six-qubit search checked 414 records from 138 trajectories, including duplicates. All 412 byte-distinct vectors have R < 1/2 at q₃ for all complex operators. These finite checks leave general six-use improvement open.

Both notes were prepared with substantial assistance from OpenAI Codex. The results await independent review and have no new Lean formalization. See the [reproduction commands](audit/update-20261223/) and [logs](audit/update-20261223/logs/).

### Local stability

The [December 21 preprint](reports/c11-quadratic-thresholds.pdf) proves the earlier bound 0.221494976. The [December 22 technical note](audit/update-20261222/) gives **q₅ < 0.221494076** via a new integer certificate at 0.2214941 and a rational variance comparison. The five-site argument rules out improvement within Euclidean distance 1/2025 of a critical triple times an arbitrary pure pair.

For six sites a paired spectral estimate retains both complex transitions. It gives a neighbourhood of all products across any three-versus-three split where the quadratic test cannot beat q₃. Its uniform radius is unknown. The search over 128 outputs of 32 optimization runs provides numerical evidence only. These are AI-assisted, unrefereed arguments. The new proofs have no Lean formalization.

Run `python -B audit/update-20261222/five/check.py` for the global bound. See the [complete checks and sources](audit/update-20261222/#5-какие-методы-сработали-и-как-это-проверить).

### Five-use certificate

At total Pauli error probability 55377/250000, 60 extra stationarity terms couple Pauli weight projections to swaps involving the auxiliary input copies. The proof checks positivity of the resulting multiplier separately. The [integer verifier](audit/update-20261220/upper/verify.py) checks 105 blocks split into 280 pieces. A [second implementation](audit/update-20261220/upper/alternate.py) shares the spin basis and residual formula and checks the contractions in another order.

A four-copy polynomial excludes neighbourhoods of the critical triple tensored with any pure pair. The improved endpoint follows from the global certificate alone. The exclusion test removes known zeros at q₃, but positivity on the entire exterior at q₃ remains open. OpenAI Codex assisted with the arguments, code, calculations and writing. The new results have no external peer review or Lean formalization.

The [local estimates](audit/update-20261219/#local-estimates-for-a-fixed-input) bound the threshold loss between d²/40000 and d²/2. Here d measures distance to a critical triple times an arbitrary pure remainder, with local unitaries, phases and site permutations allowed. On five uses the two bounds apply for d ≤ 1/2300. On six uses they require distance at most 1/5000 to a product of **two** critical triples. The [search](audit/update-20261219/#what-happened-in-the-six-use-search) found no improvement in 240 starts. The full six-use space remains open.

The [stabilizer paper](paper/stabilizer-factors.md) proves a different kind of reduction. For 3(1 − 1/√2)/4 ≤ q ≤ 3/4, one can remove any finite number of independent pure stabilizer factors of up to eight sites each, including local rotations, while preserving the optimal transition ratio for the companion channel. The transition vector can be entangled across all sites. The [one-logical-qubit calculation](audit/update-20261216/outer/) gives a sharp threshold of about 0.220033343552 for stabilizer code lengths three through six.

The [technical appendices](reports/appendices-ru.pdf) include the independent-triple removal argument, the case of at most five nonzero coordinates in a local product basis on five sites, and additional families on six sites. The [appendix checks](audit/appendices/README.md) have separate platform requirements.

Mikita Aharodni developed the four- and five-use preprints and subsequent notes with extensive OpenAI Codex assistance in derivations, search, verification and writing. These results have no external peer review or Lean formalization. See the [verification guide](BLOCK-AUDIT.md) and [input files](audit/blocks/).

## Exact threshold of the three-use quadratic test

Let Φ be the adjoint of three independent copies of the depolarizing channel. Define q₃ as the supremum of q at which some complex 8 by 8 output matrix L violates the operator inequality

~~~math
2\Phi(L)\Phi(L)^\dagger \preceq \Phi(LL^\dagger+L^\dagger L).
~~~

The [three-use preprint](reports/three-use-threshold-en.pdf) establishes two results at fixed length.

* **All input states.** The exact threshold q₃ equals the parity threshold computed in the [preceding note](https://github.com/qqhgdkktu/depolarizing-threshold/tree/3a7869c6a18d6b604e306536a5cefe42f381dd16). The equality ray is unique up to local unitaries, permutations and normalization. At the threshold every nonscalar equality case has a first vector proportional, in a suitable basis, to the sum of the three single-excitation words plus approximately 0.0963962977 times the all-ones word.
* **One qubit through three uses.** For q₃ ≤ q ≤ 3/4 and any deterministic qubit encoder and decoder, the entanglement fidelity at the maximally mixed input is strictly below (1 + 3/√2)/4 ≈ 0.78033009. This upper bound is not asserted to be tight. See Proposition 4 for the equality argument.
* **Scope.** The interval of width 10⁻³² and the algebraic degree concern q₃. An arbitrary transmission code may be much longer. No equality between q₃ and q∗ is known.

The proof uses a [real singular value decomposition](paper/chamber.tex) to reduce an arbitrary three-qubit ray to a point of a tetrahedron and a direction on a sphere. Near the possible equality axis, an exact block identity transfers the earlier parity result to mixed-parity rays. Away from the axis, a finite family of tangent intersections covers the curved boundary by convexity. Polarization then covers all amplitudes. Both the [integer Pauli calculation](audit/cover.cpp) and the [matrix-unit calculation](audit/alternative/basis.py) verify 180 angular nodes and 46,051 terminal tetrahedra. The [verification record](COVER-AUDIT.md) explains the analytic coverage and rounding bounds.

### The parity calculation used in the proof

For orthonormal inputs u and v, let T be three independent uses of the channel. The test seeks an output matrix Z with

~~~math
2|\operatorname{Tr}(ZC)|^2>\operatorname{Tr}[\rho(ZZ^\dagger+Z^\dagger Z)],
\quad \rho=T(uu^\dagger),\quad C=T(vu^\dagger).
~~~

The three-use test is a sufficient condition for a possibly much longer code. It gives no practical rate or block length at this endpoint. The lower witness improves the total error probability in [Goel, §6.6](https://github.com/david44hello/paper_depolarizing-capacity-quadratic-criterion/blob/a2293a937630467c832501e0b6d46089a644467e/paper_S013_v1.04.tex#L849-L886) by about 1.58 × 10⁻⁹. The optimization also establishes where this entire family stops.

~~~math
\begin{aligned}
q_A&=0.22139222157712458061741315580171,\\
q_A &< q_3 = q_{\rm par} < q_A + 10^{-32}, \qquad q_{\rm par}\leq q_*.
\end{aligned}
~~~

1. **Existence.** The [integer witness](audit/transition.py) uses two rays and an 8 by 8 matrix. The [Lean proof](formal/Transition.lean) recomputes both integer sums. The [Pauli calculation](audit/pauli.py) gives the same sign and independently reproduces Goel’s earlier tilted pair.
2. **Optimality within the class.** Local phases, flips and permutations reduce the problem to four ordered nonnegative amplitudes. Two [homogeneous determinants](audit/parity.py) exclude all but a small neighborhood. [Interval bounds on the Hessian](audit/curvature.py) prove that the three largest amplitudes coincide at the crossing.
3. **Exact value.** The [degree-87 polynomial H](evidence/H.txt) is given in ascending powers with one integer per line. Its unique root s in the corresponding squared visibility interval gives the threshold by the formula below. [Elimination](audit/algebraic.py) and an [independent determinant check](audit/orbits.py) establish the degree.
4. **Inner repetition codes.** Near this crossing the channel restricted to the two length-m repetition words is antidegradable exactly for m ≥ 13. The [rational comparisons](audit/check_repetition.py) and [extension proof](paper/repetition.tex) apply to this encoding restriction. They give no general converse for shorter blocks or other encoders.

~~~math
q_{\rm par}=\frac34(1-\sqrt{s}),\quad
H(s)=0,\quad
\left(1-\tfrac43(q_A+10^{-32})\right)^2<s<\left(1-\tfrac43q_A\right)^2.
~~~

## An explicit finite block at q = 0.2085

The [fourth preprint](reports/dicke-blocks-en.pdf) gives a Dicke input with **positive coherent information for every integer M ≥ 4.2 × 10¹³⁹** at 0 ≤ q ≤ 0.2085. At M = 8.4 × 10¹³⁹ the rate exceeds 2.9 × 10⁻²⁷⁵ qubits per use. These are sufficient lengths. The optimum is unknown.

[Yi Yu's condition C2](https://doi.org/10.5281/zenodo.25221988) uses a modified Dicke comb centered at 800. At the same limiting visibility 0.7213, a one-sided estimate gives a sufficient length of 7 × 10¹⁹⁸. Evaluating that input directly at visibility 0.722 gives 8.4 × 10¹⁹⁷. The shortest bound uses center 550 and different input and output cutoffs. The [audit](DICKE-AUDIT.md) reports both spectral methods and the scope of the twelve Lean checks. The general threshold remains open.

### Earlier finite block

The 12 December preprint gives a complementary result. A direct spectral calculation and an analytic error estimate yield a rate above 5 × 10⁻⁴⁶⁷ qubits per channel use with a sufficient block length of 10²⁴⁰. The rate estimate is evaluated at 0.2085. It extends to smaller q by adding noise at the receiver. The new lower witness uses a different proof.

1. **[A lower spectrum and one scalar trace deficit](notes/spectrum.md).** Construct the receiver and joint states in three residue sectors. Certify lower eigenvalue lists by Gram residuals, Ritz comparison and Weyl bounds. Charge all remaining trace, including the overflow flag, to an entropy error interval. The approximate eigensolver supplies a candidate basis only.
2. **[A finite block from a limiting sign](notes/finite.md).** Project to common output levels and forget the spin label before taking entropies. Centering cancels the first-order fluctuations. This yields a trace-distance estimate $`10^{10}/M`$ in the stated parameter rectangle. The [coding theorem](https://arxiv.org/abs/quant-ph/0304127) then converts a block sign into a rate.
3. **[Two-point transfer](notes/transfer.md).** Independently of the direct runs, a monotonicity argument using a thermal bath, Chebyshev approximation and a Gauss–Radau endpoint weight gives $`q_*>0.208350005`$ **conditional on the two archived spectral inputs** of [Yu](https://zenodo.org/records/25074864). The negative control bounds the variation of one witness. It says nothing about a converse for other inputs.
4. **[Distance from channels admitting two identical outputs](notes/extension-distance.md).** A separate analysis gives the fixed-noise exponent and the transition on the $`1/\sqrt n`$ scale. The distance is not a capacity formula. [Two displaced Gaussian states](notes/gaussian-pairs.md) explains why one simpler repetition construction stops earlier.

### Interval enclosures for the decoded channel

| Total error | Decoded coherent information in bits | Evidence |
|---|---:|---|
| 0.2055 | $`(3.63553384\pm0.00000000112)\times10^{-44}`$ | [256-bit log](evidence/2055.log) |
| 0.2072 | $`(6.339168321\pm0.000000000731)\times10^{-96}`$ | [448-bit log](evidence/2072.log) |
| 0.2084 | $`(6.3757\pm0.0000336)\times10^{-189}`$ | [736-bit log](evidence/2084.log) |
| 0.2085 | $`(7.1522794\pm0.0000000518)\times10^{-227}`$ | [864-bit log](evidence/2085.log) |

Each number is for a decoded **bosonic** output. Division by an appropriate finite qubit block length comes only after a transfer with an error bound. The repeat runs at [0.2084](evidence/shift-2084.log) and [0.2085](evidence/replay-2085.log) are documented in the [verification report](AUDIT.md). Recomputing a spectrum requires running the corresponding command.

## Reproduction

Tested with Python 3.12, Lean 4.36.0 and Apple Clang 21. The three-use cover and its tests require a C++17 compiler supporting signed 128-bit integers (Clang or GCC). Set CXX to the compiler executable if needed. No GPU, credentials or paid service are needed. From the root of [mathematical-proofs](../../), enter the C11 directory first. Run all subsequent commands from there.

~~~sh
cd tasks/depolarizing-threshold
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python audit/certificate.py
python audit/run_cover.py
python audit/check.py
python audit/bounds.py
python -m audit.repeats
python audit/lean.py
~~~

For the latest five- and six-use calculations and the stabilizer paper, use the same Python environment with the pinned numerical dependencies. Run these commands from `tasks/depolarizing-threshold/`.

~~~sh
python -m pip install -r audit/update-20261219/requirements.txt
python -B audit/update-20261220/check.py
python -B audit/update-20261219/check.py
python -B audit/stabilizer-factors/replay.py
~~~

The [19 December replay guide](audit/update-20261219/#reproduction) identifies the exact, interval and numerical checks. The [stabilizer supplement](audit/stabilizer-factors/) gives the expected terminal markers. The [16 December supplement](audit/update-20261216/#reproduce-the-results) has its own replay steps.

For the two follow-up papers install `python -m pip install -r audit/blocks/requirements.txt` and run `python -B audit/blocks/check.py four upper`. The [block audit](BLOCK-AUDIT.md) gives the full verification procedure.

For the fourth preprint, follow the [Dicke verification guide](DICKE-AUDIT.md). Start with `python audit/dicke.py` for the exact length budgets, then run `python audit/edge.py --case compact` and `python audit/dicke_alternative.py` for the two spectral calculations.

For the proof beyond the parity class, run **python audit/run_cover.py**. The option **--primary** uses only the Python standard library and a C++ compiler. The complete run adds the alternative basis and a numerical check against Kraus operators. [Cover.lean](formal/Cover.lean) checks selected scalar and geometric arguments. The programs that construct and check all matrices run outside Lean.

For the lower sign alone run **python audit/transition.py** with the standard library. The nine calculations in **python audit/certificate.py** verify the [underlying parity and repetition results](PARITY-AUDIT.md), including two reconstructions of the determinant polynomials.

The [test suite](tests) includes small Kraus sums for both convolution paths, a dense one-to-six-qubit spin calculation, 12,840 exact spin coefficients up to nine sites, normalization, mutation tests and Bell projection identities. The [rational ledger](audit/check.py) runs on the Python standard library alone. Install the version of Lean in [lean-toolchain](lean-toolchain) and place its binaries on PATH. The formalization uses only the bundled standard library.

### Full spectral calculations

~~~sh
python audit/bounds.py --rerun 2055
python audit/bounds.py --rerun 2072
python audit/bounds.py --rerun 2084
python audit/bounds.py --rerun 2085
python -m audit.shift
python audit/replay.py
~~~

The smaller checks and the spectral calculations are separate. A second construction at 0.2084 uses binomial translations in [shift.py](audit/shift.py). The [880-bit repeat](audit/replay.py) at 0.2085 varies the precision, factor cutoff and entropy evaluation while keeping the channel kernel. The [driver](audit/bounds.py) calls the spectral program, then checks the entire displayed ball against the endpoints of Table 1 with exact rational arithmetic. Without the rerun flag it only checks saved logs. The spectral program also tests the sign in Arb before rounding for display. A failed Gram bound or exhausted polar refinement aborts the run. The [proof and conventions](notes/spectrum.md) give the input parameters and the role of every cutoff.

### External records used for the two-point argument

~~~sh
curl -fL 'https://zenodo.org/api/records/25074864/files/mu800_supplement.zip/content' -o mu800_supplement.zip
python audit/check.py --archive mu800_supplement.zip
~~~

This command verifies the archive digest, its manifest and the transcribed fields without executing any code from the archive. It checks the corrections and budgets with exact fractions. It does not recompute the two historical spectra. Program A has a provenance-recorded rerun at $`t=0.7222`$ only. See [Yu's supplement](https://zenodo.org/records/25074864) for the original producer commands.

### Lean statements and scope

| File | Checked in Lean | Outside Lean |
|---|---|---|
| [Dicke.lean](formal/Dicke.lean) | Scalar one-sided comparison, visibilities, remainder arithmetic and seven length or rate budgets | Spin decomposition, expansion, evaluation of moments and spectra, entropy and coding arguments |
| [Cover.lean](formal/Cover.lean) | Chamber inequalities, arc interpolation, bisection, polar cap identity, truncation and the conditional quadratic error bound | State reduction, actual matrix entries and residual checks, fidelity proof |
| [Transition.lean](formal/Transition.lean) | Visibility, orthogonal input rays, channel entry sums, strict transition and two rational margin bounds at the new endpoint | Channel interpretation, Gaussian extraction, parity optimum, capacity |
| [Cloner.lean](formal/Cloner.lean) | Two marginals, real Gram extension iff $`4q\ge1`$ for $`q\le1`$, Bell monogamy, single-site identities | Choi correspondence, coding and asymptotic arguments |
| [Transfer.lean](formal/Transfer.lean) | Normalization, simulations, scalar bounds and implication from the polynomial estimates | Analytic continuation, quadrature and the spectral inputs |
| [Entropy.lean](formal/Entropy.lean) | Aggregation of pointwise entropy errors over matched lower spectra, scalar sign at 0.2085 under explicit hypotheses | Eigenvalue matching, logarithms, numerical deficits |
| [Rate.lean](formal/Rate.lean) | Arithmetic and ordered-ring implication of supplied spectral, continuity, processing and coding inequalities | Proof of the operator and entropy hypotheses |

The [audit driver](audit/lean.py) checks the coverage of all 72 named theorems, compares kernel elaboration output to the committed transcripts and permits only the standard axioms `propext`, `Classical.choice` and `Quot.sound`. None of the Lean statements asserts the exact capacity threshold.

## Literature and attribution

* [Shor and Smolin, p. 7](https://arxiv.org/pdf/quant-ph/9604006v2#page=7) ask the threshold question in fidelity units, $`f=1-q`$.
* [Ganesan, Appendix A.1](https://arxiv.org/pdf/2610.35579v1#page=27) reports a certified per-Pauli value 0.064966, hence total error 0.194898.
* [Ahmed et al., Theorems 2 and 6](https://arxiv.org/pdf/2609.39747v3#page=4) prove the symmetric-to-Gaussian limit and report a numerical witness at 0.2029161.
* [Henry, Theorem 3.1](https://zenodo.org/records/24990550) reports the mod-3 Fock–Gaussian comb at 0.2072. Our direct calculation uses the same input with a different receiver cutoff. [Patel](https://zenodo.org/records/25025347) reports 0.20745 at a specified block length.
* [Yu's finite calculation](https://zenodo.org/records/25074176) gives the finite-spin formula. [Yu's decoded-limit calculation](https://zenodo.org/records/25074864) reports 0.20835. At $`3(1-1/\sqrt{2})/4`$ the Gaussian limiting channel itself admits a symmetric extension by the [Gaussian channel criterion](https://arxiv.org/pdf/1904.02692#page=3). That limitation applies only to positive-limit witnesses.
* [Yu, Lemma 1](https://zenodo.org/records/25136214) treats the Gaussian positivity problem. [Goel, §§2–3 and 6](https://zenodo.org/records/25162753) gives the quadratic criterion and a three-use witness at 0.22139222. Both are preprints. The validity of the capacity implication depends on the transfer argument.
* [Universal cloning](https://arxiv.org/abs/quant-ph/9705038) and [antidegradable qubit channels](https://arxiv.org/abs/1712.03399) supply context for the upper bound.

Artificial intelligence assisted the derivation, implementation, checks and writing. No peer review or priority is claimed. [Audit scope](AUDIT.md) and [document build](paper/README.md) are included. See the [BibTeX entry](CITATION.bib), [citation metadata](CITATION.cff) and [file digests](SHA256SUMS). The [original archived computation and preprints](https://github.com/qqhgdkktu/depolarizing-threshold/tree/ed970b2983c2821b191a800a50ff1f408cdfde5d) identify the exact revision used for the December 12 spectral results.

## По-русски

**29 декабря.** [Симметрические блоки](reports/broadcast-ru.pdf), [ограничения на декодирование](reports/readout-ru.pdf) и [перенос измерений](reports/shared-ru.pdf). Получены оценки при любой длине с условиями на симметрию, измерение или средний вход. Общая задача C11 остаётся открытой.

**29 декабря.** [Пять базисных слов на пяти кубитах](reports/five-words-ru.pdf). Точный порог в этом классе равен q₃. Для улучшения нужны хотя бы шесть ненулевых коэффициентов в каждом произведении локальных ортонормированных базисов. [Проверка](audit/five-words/) охватывает произвольные комплексные амплитуды и операторы. Общий вопрос о q₅ остаётся открытым.

**27 декабря.** [Порог для четырёх базисных слов на пяти кубитах](audit/four-words/) равен q₃. Поэтому для улучшения нужны хотя бы пять ненулевых амплитуд в любом произведении локальных ортонормированных базисов. Равенство q₅ = q₃ для произвольных входов остаётся открытым.

**[Операторы степени до двух](reports/c11-degree-two-ru.pdf).** Для произвольного пятикубитного входа и всех одно- и двухкубитных слагаемых одновременно получен точный порог 3(1 − 1/√2)/4. Равенство с нескалярным оператором на границе возможно ровно для произведений хотя бы по одному из 15 разрезов.

**[Три обязательных веса Паули](reports/c11-pauli-weights-ru.pdf).** Для произвольной степени и неположительной формы при q₃ установлены необходимые доли весов 1, 2 и 3. После удаления скалярной части они строго больше 45%, 4,1% и 2,05% квадрата нормы Гильберта–Шмидта. Обе работы подготовлены при существенном участии OpenAI Codex и ожидают независимой проверки.

Из корня [общего репозитория](../../) перейдите в каталог проекта командой `cd tasks/depolarizing-threshold`. Команды проверки приведены в [Reproduction](#reproduction).

**Общий порог квантовой пропускной способности остаётся открытым.** Для квадратичного критерия на трёх независимых применениях канала найден точный порог без ограничений на чётность или вещественность входов. Он равен ранее найденному порогу для входов фиксированной чётности. Это алгебраическое число степени 174. В [работе о четырёх применениях](reports/four-use-en.pdf) доказано q₄ = q₃. Для улучшения результата в рамках критерия потребуется как минимум пять применений.

**Три базисных слова.** При 3–8 использованиях канала [порог пары Гоэла](https://hexagonmath.org/pdf/2612.01781v1#page=19) точен для всех входов с поддержкой до трёх слов в одном произведении локальных ортонормированных базисов. [Расширенная заметка](reports/three-words-ru.pdf) · [Проверки](audit/three-words/).

**Для пяти кубитов получена граница q₃ ≤ q₅ < 0,221493956.** [Заметка от 26 декабря](reports/c11-filters-ru.pdf) содержит условие на пять производных. [Код и данные](audit/update-20261226/) включают точную проверку сертификата и интервальные проверки 68 шестикубитных входов. В [уточнённой работе о степени до двух](reports/c11-degree-two-ru.pdf) исправлена константа устойчивости. Теперь она равна 1/250000.

**Результаты 23 декабря.** [Оценки на произведениях](reports/c11-products-ru.pdf) и [единый радиус для всех 15 разрезов](reports/c11-radius-ru.pdf) получены при существенном участии OpenAI Codex. Достаточный радиус равен 1,77 × 10⁻¹⁰ для всех разрезов и 6,1 × 10⁻⁷ для разрезов 2 + 3. На шести кубитах проверены 414 записей. Равенство q₅ = q₃ и возможность улучшения на шести кубитах остаются открытыми. [Доказательства, код и журналы](audit/update-20261223/). Внешней рецензии и формализации новых выводов в Lean нет.

[Оценка от 22 декабря](audit/update-20261222/). [Записка от 20 декабря](audit/update-20261220/) уточняет прежнюю границу 0,221557 и даёт способ исключить окрестности точек равенства. В [первой работе](reports/five-use-en.pdf) верхняя граница была 0,221702, в [дополнении](audit/update-20261216/) её удалось снизить до 0,221570. В [записке от 19 декабря](reports/local-bounds-ru.pdf) приведены новый сертификат и двусторонняя оценка потери порога вблизи состояний с критической тройкой. [Текст доказательства](audit/update-20261219/proof-ru.md) · [Код и данные](audit/update-20261219/) · [Проверка](audit/update-20261219/#reproduction).

На шести кубитах локальная оценка действует на расстоянии до 1/5000 от произведения двух критических троек. Из 720 сохранённых точек в 16 возник отрицательный знак при вычислениях с плавающей точкой. Интервальная проверка исключила нарушение во всех 16 случаях для любого оператора. Вопросы о равенстве q₅ = q₃ и возможности q₆ > q₃ остаются открытыми.

В [статье от 17 декабря](paper/stabilizer-factors.md) показано, когда можно удалить независимые стабилизаторные множители размером до восьми кубитов каждый. Вектор перехода может быть запутанным. [Проверки статьи](audit/stabilizer-factors/) охватывают 309 представителей и 60 845 ненулевых синдромов. Новые работы подготовлены с существенной помощью OpenAI Codex. Внешней рецензии и формализации этих результатов в Lean пока нет.

В [приложениях на русском языке](reports/appendices-ru.pdf) разобраны удаление независимой тройки и все 201 376 наборов из пяти базисных слов на пяти кубитах. Ограничение относится к числу ненулевых координат в одном произведении локальных ортонормированных базисов. В приложениях D и E рассмотрены дополнительные семейства на шести кубитах. [Код и условия проверки](audit/appendices/README.md).

При суммарной вероятности ошибки Паули q = 0,22139222157712458061741315580171 проверено строгое нарушение неравенства. Вывод о положительной скорости опирается на аналитические результаты Юя и Гоэла. При q = 1/4 пропускная способность равна нулю. Точная граница для трёх применений и оценка верности передачи одного кубита доказаны отдельно от перехода к асимптотической пропускной способности.

* **Более короткие блоки Дикке.** При q ≤ 0,2085 получена положительная когерентная информация для любого целого M ≥ 4,2 × 10¹³⁹. Минимальная длина неизвестна. [Русский PDF](reports/dicke-blocks.pdf) · [Word](reports/dicke-blocks.docx?raw=true) · [Английский препринт](reports/dicke-blocks-en.pdf) · [Проверки](DICKE-AUDIT.md) · [Архив](reports/dicke-blocks-reproducible.zip?raw=true).
* **Все трёхкубитные состояния** — [русский PDF](reports/three-use-threshold.pdf), [редактируемый Word](reports/three-use-threshold.docx?raw=true), [английский препринт](reports/three-use-threshold-en.pdf), [проверки](COVER-AUDIT.md), [Lean](formal/Cover.lean).
* **Расчёт для заданной чётности** — [русский PDF](reports/three-use-parity.pdf), [Word](reports/three-use-parity.docx?raw=true), [английский препринт](reports/three-use-parity-en.pdf), [проверки](PARITY-AUDIT.md).
* **Явная оценка скорости при q = 0,2085** — [русский PDF](reports/depolarizing-threshold.pdf), [Word](reports/depolarizing-threshold.docx?raw=true), [английский препринт](reports/depolarizing-threshold-en.pdf), [версия от 12 декабря](https://github.com/qqhgdkktu/depolarizing-threshold/tree/f43a872b1b9c20f501797c670a5201db5098c95c).

Автор — Mikita Aharodni. В работе применялись инструменты ИИ. Формализация в Lean частичная. Внешнего рецензирования не было. [Команды для воспроизведения](#reproduction).
