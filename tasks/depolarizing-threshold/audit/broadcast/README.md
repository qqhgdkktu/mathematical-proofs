# A sharp antidegradability threshold for permutation-averaged blocks of depolarizing channels

Mikita Aharodni · 29 December 2026 · Preprint for technical review

[English PDF](../../reports/broadcast-en.pdf) · [English source](../../paper/broadcast-en.tex) · [Русский PDF](../../reports/broadcast-ru.pdf) · [Русский исходник](../../paper/broadcast-ru.tex)

Partition the qubits into blocks of size at least two and average independently over permutations in each block. The resulting depolarizing channel is antidegradable for every length and every such partition exactly when q ≥ 0.2430696215572238… in the range 0 ≤ q ≤ 3/4. The endpoint is fixed by the spin-one sector of a pair. Explicit two-output channels on pairs and triples give the converse for arbitrary block sizes. The entanglement fidelity for one logical qubit is at most 3/4 for encoders supported on the product of the symmetric subspaces or for decoders invariant under these permutations. We also quantify the asymmetry required for exponentially small error. The unrestricted capacity threshold remains open.

Here q is the total probability of the three nonidentity Pauli errors for the channel in [Open Quantum Problems C11](https://openquantumproblems.com/p/C11). We use 0 ≤ q ≤ 3/4 and the Bloch multiplier t = 1 − 4q/3. The paper gives a restricted result. It leaves C11 open.

## Reproduce the checks

From this directory, with Python 3.12 and assertions enabled, run

    uv run --no-project --python 3.12 --with-requirements requirements.txt python -B check.py

The dependencies are pinned to NumPy 2.3.5, SymPy 1.14.0 and mpmath 1.3.0. The input data are included. Compare the output with [verification.log](verification.log). Look for `PASS broadcast` in the last line. Floating-point diagnostics can vary slightly across platforms.

Combines exact spin embeddings, a quartic root bracket and two-output moment tests with an independent numerical construction by the raising operator and the Casimir. The latter compares both physical marginals on 58 matrix-unit tests to tolerance 10⁻¹². The entropy and random-swap tests use small states with seed 20261229. The general representation and entropy arguments are in the paper.

## Scope of verification

OpenAI Codex contributed extensively to the research, proofs, software, checks, writing and translation. No independent human review or formal verification. A separate Codex pass audited the manuscript. These scripts verify the stated finite steps. The arguments covering every length are mathematical proofs in the preprint and have no Lean certification.
