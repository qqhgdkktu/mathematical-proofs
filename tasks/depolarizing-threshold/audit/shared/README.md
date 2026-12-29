# Common linear lifts of measurements for the qubit depolarizing channel

Mikita Aharodni · 29 December 2026 · Preprint for technical review

[English PDF](../../reports/shared-en.pdf) · [English source](../../paper/shared-en.tex) · [Русский PDF](../../reports/shared-ru.pdf) · [Русский исходник](../../paper/shared-ru.tex)

Suppose one linear map to the environment reproduces the means of all Pauli measurements and Clifford-rotated Bell measurements on disjoint pairs, with arbitrary classical processing. For 0 < q < 1/4 its worst-case root mean square grows at least exponentially in the number of allowed pairs. Allowing the map to depend on a product basis changes the conclusion. At q ≥ 0.243652, if the encoded maximally mixed logical qubit is diagonal in that basis, every decoder has entanglement fidelity at most 0.756349, independently of length. We also give weighted estimates for coherences and a certified interval for a single transition rate. The obstruction to a common map leaves the general capacity question open.

Here q is the total probability of the three nonidentity Pauli errors for the channel in [Open Quantum Problems C11](https://openquantumproblems.com/p/C11). We use 0 ≤ q ≤ 3/4 and the Bloch multiplier t = 1 − 4q/3. The paper gives a restricted result. It leaves C11 open.

## Reproduce the checks

From this directory, with Python 3.12 and assertions enabled, run

    uv run --no-project --python 3.12 --with-requirements requirements.txt python -B check.py

The dependencies are pinned to NumPy 2.3.5 and python-flint 0.9.0. The input data are included. Compare the output with [verification.log](verification.log). Look for `PASS shared` in the last line. Floating-point diagnostics can vary slightly across platforms.

Checks Pauli identities, rotation invariants, the four-site test, and 1,153 rational Bernstein inequalities at q = 0.249 using u384.txt. The interval 0.720879 < ρ < 0.726124 concerns a single transition cost. Run python3 transition.py for this certificate alone. Finite compression, matching and dense matrix tests supplement the analytical arguments. The companion paper on measurement restrictions supplies the fidelity inequalities.

## Scope of verification

OpenAI Codex contributed extensively to the research, proofs, software, checks, writing and translation. No independent human review or formal verification. A separate Codex pass audited the manuscript. These scripts verify the stated finite steps. The arguments covering every length are mathematical proofs in the preprint and have no Lean certification.

The argument uses the [companion preprint](../../reports/readout-en.pdf) for the fidelity estimates. Its checks are [here](../readout/).
