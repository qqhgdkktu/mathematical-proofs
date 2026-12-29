# Measurement restrictions on decoding the qubit depolarizing channel

Mikita Aharodni · 29 December 2026 · Preprint for technical review

[English PDF](../../reports/readout-en.pdf) · [English source](../../paper/readout-en.tex) · [Русский PDF](../../reports/readout-ru.pdf) · [Русский исходник](../../paper/readout-ru.tex)

How much can a decoder recover if even one logical measurement has restricted form? For arbitrary encoding and block length, the entanglement fidelity is at most 0.758076 when both effects of such a measurement remain positive under every partial transpose and q ≥ 0.243652. For Bell measurements on disjoint pairs followed by classical processing, q ≥ 0.225345 suffices. We construct observables on the environment with the same first moment and a controlled second moment. The block thresholds concern these comparisons. The unrestricted capacity threshold remains open.

Here q is the total probability of the three nonidentity Pauli errors for the channel in [Open Quantum Problems C11](https://openquantumproblems.com/p/C11). We use 0 ≤ q ≤ 3/4 and the Bloch multiplier t = 1 − 4q/3. The paper gives a restricted result. It leaves C11 open.

## Reproduce the checks

From this directory, with Python 3.12 and assertions enabled, run

    uv run --no-project --python 3.12 --with-requirements requirements.txt python -B check.py

The dependencies are pinned to NumPy 2.3.5 and python-flint 0.9.0. The input data are included. Compare the output with [verification.log](verification.log). Look for `PASS readout` in the last line. Floating-point diagnostics can vary slightly across platforms.

Checks 81 mixed Pauli Gram blocks, exact threshold brackets for block sizes 2 through 20, and the Bell polynomial and its discriminant. Separate floating-point tests check small matrices and spectra. The estimates for arbitrary length rely on the analytical proofs.

## Scope of verification

OpenAI Codex contributed extensively to the research, proofs, software, checks, writing and translation. No independent human review or formal verification. A separate Codex pass audited the manuscript. These scripts verify the stated finite steps. The arguments covering every length are mathematical proofs in the preprint and have no Lean certification.
