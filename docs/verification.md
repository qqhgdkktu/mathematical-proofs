# Verification guide

| Mark | Lean coverage |
| --- | --- |
| ✅ | Lean verifies the complete stated result. |
| 🟢 | The proof relies on computer-assisted checks and has partial Lean coverage. |
| 🟡 | Lean verifies selected statements or proof steps. |
| ⬜ | No Lean formalization is available. |

Record proof scope, formalization, reproducibility, independent mathematical review, and external peer review separately. A finite check covers its documented range. A conditional Lean theorem retains its stated hypotheses.

## SubsetConnectivity

From the repository root, run `sh tasks/tree-covers/check.sh python` with Python 3.10 or later. To build the formal proofs, run `sh tasks/tree-covers/check.sh lean` with the pinned Lean toolchain. The [problem page](../tasks/tree-covers/) documents the compiler requirements and separate finite search.

The [Lean guide](../tasks/tree-covers/lean/README.md) identifies the proved upper bound and formalized lower-bound components. The [finite search](../tasks/tree-covers/search/README.md) and its [second implementation](../tasks/tree-covers/checks/independent.md) treat the nine-vertex case. The [written proof](../tasks/tree-covers/proof/proof.md) contains the general topology argument. The preprint reports AI-assisted review.

## Gyárfás–Lehel tree packing

From the repository root, run `python3 -I -B tasks/gyarfas-lehel/check_caterpillars.py`. The [reproduction guide](../tasks/gyarfas-lehel/#reproduction) includes boundary tests, a second implementation in C++20 and the separate Fishburn comparison. The C++ program checks all 682,301 eligible ordered profiles through n = 22. Both implementations come from the same Codex session.

The [written argument](../tasks/gyarfas-lehel/CATERPILLARS.md) proposes a sufficient condition for all orders. It has no Lean formalization or independent mathematical review.

## Qubit depolarizing channel (C11)

### Degree two and necessary Pauli weights

Run the following commands from the repository root with CPython 3.12. Keep assertions enabled. Both directories use the same pinned packages. The second verification also needs C++17 with `__int128` support.

~~~sh
cd tasks/depolarizing-threshold
python -m pip install -r audit/degree-two/requirements.txt
python -B audit/degree-two/replay.py
python -B audit/pauli-weights/replay.py quick five degree six diversity
~~~

The [endpoint proof](../tasks/depolarizing-threshold/audit/degree-two/PROOF.md) permits arbitrary pure inputs and restricts the operator to Pauli degree at most two. Expect `PASS degree-two endpoint and pair stability checks`. The two implementations share the spin basis and FLINT. They check 9,046 coefficients and agree on the ranks of the four positive matrices. The pair estimate also uses nine polynomial coefficient matrices of order 27. The [optional rebuild](../tasks/depolarizing-threshold/audit/degree-two/rebuild.py) uses a C++17 compiler and a temporary directory.

For the [Pauli weight note](../tasks/depolarizing-threshold/audit/pauli-weights/), `five` verifies six certificates and compares two exact contractions. The earlier finite precision bound on the degree-two threshold in `degree` is superseded by the endpoint proof. The six-use part only tests 144 specified inputs. The `logs` mode compares stored logs without verifying the certificates again. Neither note has been formalized in Lean or independently peer reviewed.

### Reproduce the earlier bounds

From the repository root, use CPython 3.12 with assertions enabled and a C++17 compiler named `c++` with `__int128` support. Install the pinned dependencies once. All five replay commands below run offline.

~~~sh
python3.12 -m venv .venv
. .venv/bin/activate
cd tasks/depolarizing-threshold
python -m pip install -r audit/update-20261219/requirements.txt
python -B audit/update-20261220/check.py
python -B audit/update-20261219/check.py
python -B audit/stabilizer-factors/replay.py
python -B audit/update-20261216/methods/replay.py hashes upper
python -B audit/blocks/check.py four upper
~~~

| Calculation | Expected output and scope |
| --- | --- |
| [23 December notes](../tasks/depolarizing-threshold/audit/update-20261223/) | In this directory install the pinned requirements, then run `python3 -B replay.py hashes radius moments six five` and `python3 -B replay.py basis intervals`. Expect positive determinant bounds at both stated radii, agreement of exact contractions at 5537349/25000000 and 288 + 126 interval checks. [Logs](../tasks/depolarizing-threshold/audit/update-20261223/logs/) cover the finite computations. Sections 1–5 of the Russian note give the analytical implications. |
| [22 December note](../tasks/depolarizing-threshold/audit/update-20261222/) | From its directory run `python -B five/check.py` for the exact global bound and `python -B branch/verify.py` for the three interval covers. Section 5 lists the additional checks needed for the local results. [Logs](../tasks/depolarizing-threshold/audit/update-20261222/logs/) |
| [20 December note](../tasks/depolarizing-threshold/audit/update-20261220/) | `PASS 55377/250000 blocks 105 pieces 280 max 558` and `Matching residual and multiplier` verify the five-use certificate. `ALL NORMAL BLOCKS PASS 10 96 2095` covers the local estimate. The exterior search is numerical. [Full log](../tasks/depolarizing-threshold/audit/update-20261220/logs/replay.txt) |
| [19 December note](../tasks/depolarizing-threshold/audit/update-20261219/) | `BOTH EXACT CHECKS PASS` for q₅ < 0.221557, `LOCAL FIVE MARGINS PASS` and `DIRECT CHECK PASS` for the local calculations. Review the [argument in Russian](../tasks/depolarizing-threshold/reports/local-bounds-ru.pdf) for the analytical steps. |
| [Six-use search](../tasks/depolarizing-threshold/audit/update-20261219/six/) | `NUMERICAL REPLAY PASS` covers 720 saved records. `ALL NEGATIVE FLOAT SCORES EXCLUDED 16` confirms interval exclusion at q₃ for the 16 inputs with a negative floating-point score. No global exclusion follows. |
| [17 December paper](../tasks/depolarizing-threshold/paper/stabilizer-factors.md) | `ENVELOPE PASS`, `COVER PASS` and `REPLAY PASS` cover the stabilizer moment calculation and the one-logical-qubit application. The [supplement](../tasks/depolarizing-threshold/audit/stabilizer-factors/) lists the separate checks. |
| [16 December supplement](../tasks/depolarizing-threshold/audit/update-20261216/) and [preprints](../tasks/depolarizing-threshold/BLOCK-AUDIT.md) | `Matching residuals and full positivity PASS 22157/100000` for the intermediate bound. `PASS four` and `PASS upper` replay the original q₄ = q₃ and q₅ < 0.221702 certificates. |

Each command must exit successfully. In the C11 directory, `shasum -a 256 -c SHA256SUMS` also checks the distributed files. The certificate checks address the fixed-use quadratic test. The transfer to quantum capacity is a separate argument.

### Checks run for this catalogue update

The local run covered the commands above, all 48 unit tests, `audit/blocks/budgets.py`, the block driver’s `records tube phase previous six` steps, the appendix driver’s `scalar slope paired` steps, and the 16 December `syndromes/replay.py` and `outer/replay.py all`. It checked the earlier cyclic and saved-vector inventories against their logs. The full earlier cyclic, vector and appendix batches, the optional optimizations, and the previous Lean builds are outside this run. The new proofs have no Lean formalization or external peer review.

### Earlier proofs and larger batches

For the [four- and five-use preprints](../tasks/depolarizing-threshold/BLOCK-AUDIT.md), install `audit/blocks/requirements.txt` from the C11 task directory. Run `python -B audit/blocks/check.py four upper` for the two central certificates. With no arguments the checker also tests neighbourhoods, cyclic families and stored inputs, including the six-use searches. The analytic proofs remain essential. The [additional families](../tasks/depolarizing-threshold/audit/appendices/README.md) have a separate checker for macOS with Accelerate. Neither new paper is formalized in Lean.

From `tasks/depolarizing-threshold/`, run `python3 audit/run_cover.py --primary` with Python 3.12 and a C++17 compiler supporting signed 128-bit integers. The [audit](../tasks/depolarizing-threshold/COVER-AUDIT.md) documents the full run, including the second implementation and rounding bounds. See the [reproduction guide](../tasks/depolarizing-threshold/README.md#reproduction) for dependencies and commands for the earlier notes.

The [Lean coverage table](../tasks/depolarizing-threshold/README.md#lean-statements-and-scope) lists the formalized statements and the arguments that remain outside Lean. The cover calculation concerns the three-use test. The general capacity threshold remains open. The audit documents AI-assisted review.

For [Shorter Dicke Blocks](../tasks/depolarizing-threshold/DICKE-AUDIT.md), run `python audit/dicke.py`, `python audit/edge.py --case compact`, `python audit/dicke_alternative.py` and `python audit/dicke_lean.py` from the same directory. The two spectral methods rebuild the entropy interval from amplitudes using FLINT. Lean checks twelve scalar declarations including seven length and rate budgets. The channel identity, asymptotic expansion, spectra, continuity and coding arguments remain outside Lean. The [standalone archive](../tasks/depolarizing-threshold/reports/dicke-blocks-reproducible.zip?raw=true) includes sources, transcripts and checksums.

## Triangular pairs with split prime factors

From the repository root, run `python3 -I -B tasks/triangular-split/check_split.py` and `python3 -I -B tasks/triangular-split/check_periods.py`. Both use the Python standard library. The first checks six certificates and two exceptional triples. The second reproduces the period counts by enumerating reduced Pell representatives. Exactly 58 of the 146 split primes up to 2000 force divisibility. See the [reproduction guide](../tasks/triangular-split/#reproduction) for the separate direct tests.

The [density argument](../tasks/triangular-split/SPLIT.md) has no independent review or Lean formalization. The conclusion about quadruples also uses the cited two-entry obstruction.

## Rational Diophantine septuples

For the [catalogue corollary](../tasks/diophantine-septuple/interior-catalogue/), use the same CSV from paper 109 v2 as in the interior-pairs comparison. In `tasks/diophantine-septuple/interior-catalogue/` run `shasum -a 256 -c SHA256SUMS` and `SAGE_PYTHON=/path/to/sage/bin/python3 sh verify.sh /path/to/data/sextuples.csv`. Exact fractions and the SageMath group law give the same four rejected candidates in rows S1832 and S2614. This corollary has no Lean formalization.

For [Interior pairs](../tasks/diophantine-septuple/interior-pairs/), enter `tasks/diophantine-septuple/interior-pairs/` and run `shasum -a 256 -c SHA256SUMS`, `python3 -B orders.py`, `python3 -B six_pairs.py`, `lean Interior.lean` and `lean Orders.lean`. Lean 4.36.0 verifies [nine algebraic statements and four counts](../tasks/diophantine-septuple/interior-pairs/lean.log). The geometric arguments are written proofs. The [catalogue comparison](../tasks/diophantine-septuple/interior-pairs/#catalogue-comparison) gives the external input, commands and scope of the SageMath checks.

For the [addendum to Proposition 4](../tasks/diophantine-septuple/six-pairs/), enter `tasks/diophantine-septuple/six-pairs/` and run `shasum -a 256 -c SHA256SUMS`, `python3 -B six_pairs.py` and `lean SixPairs.lean`. The [six auxiliary statements](../tasks/diophantine-septuple/six-pairs/lean.log) include the central secant inequality. The geometry is a written proof. See the [reproduction instructions](../tasks/diophantine-septuple/six-pairs/#verification) for the optional 4,388-row check and three SageMath controls.

For the [N5 preprint](../tasks/diophantine-septuple/n5/), enter `tasks/diophantine-septuple/n5/` and run `shasum -a 256 -c SHA256SUMS` and `sh run.sh cover` with Python 3.10 or later. These commands suffice for the 60 marked cases. The full `sh run.sh all` additionally uses C++20 with GMP, cypari2 and Lean 4.36.0. The [recorded run](../tasks/diophantine-septuple/n5/checks.log) includes the four-cycle and complete-array checks, both numerator screens and the audit of fourteen auxiliary Lean statements. A [separate SageMath implementation](../tasks/diophantine-septuple/n5/audit/notes.txt) checks the marked cases. The full proof has no external peer review.

Run the following inside `tasks/diophantine-septuple/` with Python 3.10 or later and pypdf. These commands exercise the input checker and validate the publication files.

```sh
python3 -m unittest discover -s tests -v
python3 report/check_collection.py
python3 report/check_manuscripts.py
python3 report/check_extensions.py
```

For the signed coefficient table in the Konavle paper, run `python3 konavle/check_paper.py` with pypdf 6.21.4 and fonttools 4.69.1. In the migration check pypdf 6.13.2 decoded the Type 1 minus glyph as a null character, causing a failed comparison. Version 6.21.4 reproduced all 16 signed coefficients from the certificate without changing the manuscript.

For the arithmetic use SageMath 10.10 with PARI 2.17.4 and Lean 4.36.0. The [Konavle driver](../tasks/diophantine-septuple/konavle/#reproduction) also needs a C++17 compiler and a pinned external archive. Run `sh unbounded/verify.sh` and `sh rank3457/verify.sh` for the [66 exclusions](../tasks/diophantine-septuple/unbounded/VERIFICATION.md) and [S3457](../tasks/diophantine-septuple/rank3457/AUDIT.md). Each accepts an output directory. Set `SAGE_PYTHON` to a Sage-enabled Python and `LEAN` to the Lean executable when needed.

For [product triples, the grid bound and the 71 affine classes](../tasks/diophantine-septuple/affine/), run `sh affine/verify.sh` from `tasks/diophantine-septuple/` with the same SageMath, PARI, Lean and C++17 tools. The [optional progression calculation](../tasks/diophantine-septuple/affine/CLASSES.md#3-five-points-and-two-laws) uses two external tables.

For the [S3457 working paper](../tasks/diophantine-septuple/torsion3457/orbits.pdf), enter `torsion3457/`, run `shasum -a 256 -c SHA256SUMS` and then `sh verify.sh full` with SageMath 10.10 and Lean 4.36.0 on PATH. The [full run](../tasks/diophantine-septuple/torsion3457/logs/full.txt) includes the three lifting certificates, a negative control and independent checks of the local directions. The [audit](../tasks/diophantine-septuple/torsion3457/AUDIT.md) specifies the seven Lean statements and the geometric assumptions. Use `sh verify.sh core` for Python 3.11+ and C++17 alone.

For the [eight-descent](../tasks/diophantine-septuple/mixed3457/), use `sh mixed3457/verify.sh` with a Sage-enabled Python and Lean 4.36.0. The [audit](../tasks/diophantine-septuple/mixed3457/AUDIT.md) describes the two local evaluations, support checks and six subsidiary Lean results. The [recorded run](../tasks/diophantine-septuple/mixed3457/logs/full.txt) gives global sign +1. For the [forcing-prime supplement](../tasks/diophantine-septuple/mixed3457/FORCING.md) alone use `python3 mixed3457/ceiling.py` and `python3 mixed3457/forcing_check.py` with Python 3.10 or later.

The [formal guide](../tasks/diophantine-septuple/formal/) and [Konavle review](../tasks/diophantine-septuple/konavle/review.md) distinguish the Lean statements from geometric and computational inputs. The classification and rank bounds have AI-assisted checks. External peer review is not claimed.
