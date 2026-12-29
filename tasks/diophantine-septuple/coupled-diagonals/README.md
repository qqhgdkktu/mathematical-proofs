# Coupled diagonals and a missing square in order-four Diophantine orbits

**Mikita Aharodni · 30 December 2026 · Research preprint**

[Paper in English](coupled-diagonals.pdf) · [TeX](coupled-diagonals.tex) · [Manuscript](coupled-diagonals.md) · [Exact checks](checks.log) · [Checksums](SHA256SUMS)

Can the four successive translates of a point on the elliptic curve of a rational Diophantine triple supply the four missing entries of a septuple? We treat translation by the regular step of order four. **The general problem remains open.**

## Results

- The two diagonal tests have a common parameter related by a fractional linear change of coordinates. The two individual tests have the same everywhere-local criterion. Their rational points still have to match.
- Five square conditions define a genus-17 curve. A further square required on the induced curve defines an unramified double cover of genus 33. At 73 the extra square fails for infinitely many positive and mixed-sign bases of positive induced rank on which the five tests pass locally at that prime.
- Two fixed genus-17 curves are everywhere locally soluble and have no rational points. One example also gives a genus-one obstruction using just three tests, each pair attainable over the rationals. A different deletion gives a genus-five obstruction.
- Four single-diagonal quotients always carry a marked point of infinite order. On the fifth its order is four exactly on regular triples. A successful orbit with nonzero diagonals would force the rank of the genus-17 Jacobian to be at least 11. The bounds 13 and 17 in Theorem 10.1 have additional explicit hypotheses. None of these numbers is a computed rank of an excluded example.

Only the separate comparison at the end of Section 8 assumes [OpenAI's Corollary 1.3](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Goldfelds-analytic-density-conjecture-and-the-2-converse-for-elliptic-curves-October-7-2026/paper.pdf). The exclusions are independent of that input. No individual generator is claimed in this comparison.

## Reproduction

Run in this directory with Python 3.10 or later and assertions enabled. The first suite requires only the standard library. The second requires SymPy and cypari2 with PARI. Activate a SageMath Python environment with GAP on the path before the last two commands. To rebuild the PDF, run Tectonic on the TeX file in a separate output directory.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B replay.py standard
python3 -B replay.py symbolic
python3 -B replay.py sage
```

With SageMath, SymPy and cypari2 together, `python3 -B replay.py` runs all nine programs. Compare the output with [checks.log](checks.log). The standard suite ran under Python 3.14.2. The full transcript used Python 3.13.18, SageMath 10.10, SymPy 1.14.0, cypari2 2.2.9 and PARI 2.17.4. The PDF used Tectonic 0.17.0.

| Proof | Files | Expected result |
| --- | --- | --- |
| Sections 1–2 | [check.py](check.py) | Both ratios, quotient maps, three fixed characters and six pairs, genus-two descent classes |
| Sections 3–5 | [certificates.py](certificates.py), [sage_audit.py](sage_audit.py) | 17 and 23 marked primes, 287 and 285 smaller good primes. The sign products are negative |
| Section 6 | [family.py](family.py) | Auxiliary reduction orders 18 and 10. Both rows fail the extra square at 73 |
| Section 7 | [three.py](three.py), [sage_hilbert.py](sage_hilbert.py) | 64, 10, 26, 38 residue tuples with signs +, +, −, + |
| Section 8 | [fixed.py](fixed.py) | Mixed cubic two-Selmer dimension 2 and good orders 36, 28. Two comparison dimensions 3 |
| Sections 9–10 | [single.py](single.py), [ranks.py](ranks.py) | Six auxiliary rank-zero curves, isogeny, mixed cubic identities and six good reductions excluding three-torsion |

The finite checks support the proofs in the paper. All inputs are included. The [rStation discussion](https://rstation.ai/r/diophantine_septuple/posts/335) and [papers 257](https://rstation.ai/problems/diophantine_septuple/papers/257/v2) and [261](https://rstation.ai/problems/diophantine_septuple/papers/261/v2) identify the questions and the first example. The paper gives the full references.

OpenAI Codex assisted with the arguments, code, writing and checks. Separate AI-assisted checks included the local certificates, torsion arguments and character counts. There has been no external peer review or Lean formalization. The article and scripts are distributed together as the author's research supplement. Third-party software and cited works retain their own terms.
