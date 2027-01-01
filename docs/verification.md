# Verification guide

| Mark | Lean coverage |
| --- | --- |
| ✅ | Lean verifies the complete stated result. |
| 🟢 | The proof relies on computer-assisted checks and has partial Lean coverage. |
| 🟡 | Lean verifies selected statements or proof steps. |
| ⬜ | No Lean formalization is available. |

Record proof scope, formalization, reproducibility, independent mathematical review, and external peer review separately. A finite check covers its documented range. A conditional Lean theorem retains its stated hypotheses.

## Bibliography and paper links

Each **Abstract** link next to a catalogued PDF leads to its record on the [research site](https://mikitaaharodni.com/research/). The offline check requires one distinct abstract page per manuscript. When updating a record, compare the SHA-256 digest of the linked PDF with the file on the abstract page. A title or a catalogue identifier alone can refer to a different edition.

From the repository root, run `python3 scripts/check_catalogue.py`. The [offline check](../scripts/check_catalogue.py) looks for duplicate identifiers, titles and PDF URLs, missing metadata, missing local papers and entries absent from the [front page](../README.md). With a local copy of the research branch, add `--research-ref origin/research` to check its PDF paths too. The script does not fetch external files or verify the arguments in them.

On December 26, 2026, the 75 distinct PDFs in the [research library](https://mikitaaharodni.com/research/papers.json) matched the 75 catalogue PDFs by SHA-256, including the two working papers on prime and composite hypotenuses. See the [plain-text guide](../llms.txt) for direct links to the problem pages and notes.

## SubsetConnectivity

From the repository root, run `sh tasks/tree-covers/check.sh python` with Python 3.10 or later. To build the formal proofs, run `sh tasks/tree-covers/check.sh lean` with the pinned Lean toolchain. The [problem page](../tasks/tree-covers/) documents the compiler requirements and separate finite search.

The [Lean guide](../tasks/tree-covers/lean/README.md) identifies the proved upper bound and formalized lower-bound components. The [finite search](../tasks/tree-covers/search/README.md) and its [second implementation](../tasks/tree-covers/checks/independent.md) treat the nine-vertex case. The [written proof](../tasks/tree-covers/proof/proof.md) contains the general topology argument. The preprint reports AI-assisted review.

## Gyárfás–Lehel tree packing

From the repository root, run `python3 -I -B tasks/gyarfas-lehel/check_caterpillars.py`. The [reproduction guide](../tasks/gyarfas-lehel/#reproduction) includes boundary tests, a second implementation in C++20 and the separate Fishburn comparison. The C++ program checks all 682,301 eligible ordered profiles through n = 22. Both implementations come from the same Codex session.

The [written argument](../tasks/gyarfas-lehel/CATERPILLARS.md) proposes a sufficient condition for all orders. It has no Lean formalization or independent mathematical review.

## Qubit depolarizing channel (C11)

### Three restrictions at arbitrary length

Run from the repository root with uv and Python 3.12. Dependencies are pinned separately. Leave assertions enabled.

    for name in broadcast readout shared
    do
        (cd tasks/depolarizing-threshold/audit/"$name" &&
         uv run --no-project --python 3.12 --with-requirements requirements.txt python -B check.py) || exit 1
    done

- [Permutation-averaged blocks](../tasks/depolarizing-threshold/audit/broadcast/) · [Log](../tasks/depolarizing-threshold/audit/broadcast/verification.log). Combines exact spin embeddings, a quartic root bracket and two-output moment tests with an independent numerical construction by the raising operator and the Casimir. The latter compares both physical marginals on 58 matrix-unit tests to tolerance 10⁻¹². The entropy and random-swap tests use small states with seed 20261229. The general representation and entropy arguments are in the paper.
- [Restrictions on decoder measurements](../tasks/depolarizing-threshold/audit/readout/) · [Log](../tasks/depolarizing-threshold/audit/readout/verification.log). Checks 81 mixed Pauli Gram blocks, exact threshold brackets for block sizes 2 through 20, and the Bell polynomial and its discriminant. Separate floating-point tests check small matrices and spectra. The estimates for arbitrary length rely on the analytical proofs.
- [Common linear lifts](../tasks/depolarizing-threshold/audit/shared/) · [Log](../tasks/depolarizing-threshold/audit/shared/verification.log). Checks Pauli identities, rotation invariants, the four-site test, and 1,153 rational Bernstein inequalities at q = 0.249 using u384.txt. The interval 0.720879 < ρ < 0.726124 concerns a single transition cost. Run python3 transition.py for this certificate alone. Finite compression, matching and dense matrix tests supplement the analytical arguments. The companion paper on measurement restrictions supplies the fidelity inequalities.

All three checks ran on the release files. The final lines start with PASS followed by the corresponding directory name. The arguments for arbitrary length have been audited with Codex and remain without human peer review or formal verification.

### Five basis words on five qubits

[English preprint](../tasks/depolarizing-threshold/reports/five-words-en.pdf) · [Russian proof](../tasks/depolarizing-threshold/reports/five-words-ru.pdf) · [Verification directory](../tasks/depolarizing-threshold/audit/five-words/) · [Recorded checks](../tasks/depolarizing-threshold/audit/five-words/logs/)

Use Python 3.12 with assertions enabled, NumPy 2.3.5, python-flint 0.9.0 and a C++17 compiler with signed 128-bit integers. All certificate data are in the repository. From its root run

    cd tasks/depolarizing-threshold/audit/five-words
    python3 -m pip install -r requirements.txt
    python3 -B audit.py
    python3 -B verify.py --jobs 4
    python3 -B pair/verify.py pair/pair.json.gz
    python3 -B pair/alternate.py pair/pair.json.gz

The audit compares all 159,936 active supports and reconstructs the coefficients. The main verifier checks 110 certificates with 60,984 positive blocks. The separate pair check is essential for the other 332 sectors. Expect 512 pieces, largest dimension 747. The last two programs must print the same SHA-256 for the exact numerator of P. They share the spin basis. The proof also uses the [three-use endpoint](../tasks/depolarizing-threshold/COVER-AUDIT.md) and [four-use equality](../tasks/depolarizing-threshold/BLOCK-AUDIT.md). These are internal checks. No external peer review or Lean proof of this extension is claimed.

### Four basis words on five qubits

[English preprint](../tasks/depolarizing-threshold/reports/four-words-en.pdf) · [Russian proof and replay instructions](../tasks/depolarizing-threshold/audit/four-words/) · [Expected output](../tasks/depolarizing-threshold/audit/four-words/results.txt)

Use Python 3.10+ with assertions enabled and a C++17 compiler supporting signed 128-bit integers. No Python packages are needed for the new certificate. From the repository root run

    cd tasks/depolarizing-threshold/audit/four-words
    python3 -B verify.py --jobs 4
    python3 -B verify.py --integer --jobs 4
    python3 -B audit.py

The two complete sign checks cover 205 cones, including both signs of the residual real part in each rectangle. The audit reconstructs the support orbits and the input-side form. For a support with a constant site, the proof uses the [earlier four-use theorem](../tasks/depolarizing-threshold/BLOCK-AUDIT.md). The new preprint has no Lean formalization or external peer review. It does not settle q₅ for general inputs.

### Three basis words

[English preprint](../tasks/depolarizing-threshold/reports/three-words-en.pdf) · [Russian note](../tasks/depolarizing-threshold/audit/three-words/) · [Replay driver](../tasks/depolarizing-threshold/audit/three-words/replay.py)

From the repository root, use a fresh Python 3.12 environment, assertions enabled, and a C++17 compiler for the additional five-use check.

```sh
cd tasks/depolarizing-threshold/audit/three-words
python3 -m pip install -r requirements.txt
python3 -B replay.py hash
python3 -B replay.py quick
python3 -B replay.py sparse
python3 -B replay.py five
python3 -B replay.py six
```

The archive pins NumPy 2.3.5, SciPy 1.16.3 and python-flint 0.9.0. The release audit checked 56 hashes, ran quick and five, and replayed the sparse and six-use calculations in parts. The exact determinant check reproduced all 443 noncritical rows, including 13 ordered subdivisions. The critical sector has 133 strictly positive coefficients and three vanishing at the root. The separate numerical comparison covers 135 inputs and 3528 sectors. The six-use interval checks covered two disjoint batches of 72 inputs and five closed balls. This is a finite sample at six uses. The three-word theorem covers the full restricted class for each length 3–8. Neither check identifies the unrestricted capacity threshold.

The author used OpenAI Codex extensively. The computational cross-checks are AI-assisted, with no external review or Lean verification of this preprint.

### Five local filters and the five-use endpoint

Run from the root with CPython 3.12, assertions enabled, and C++17 with 128-bit integer support.

~~~sh
cd tasks/depolarizing-threshold/audit/update-20261226
python -m pip install -r requirements.txt
python -B replay.py full
~~~

Expect `PASS full`. The [proof](../tasks/depolarizing-threshold/audit/update-20261226/) separates the numerical search from the checks. The two polynomial calculations give a square-free denominator of degree 2046. They establish genericity only. The five-use certificate at 55373489/250000000 uses 105 blocks split into 280 pieces. The two contractions share the spin basis. The relative comparison checks 95 leading minors. The 68 six-use interval checks apply only to the stored rays. The example with correlated errors concerns a different channel.

### Degree two and necessary Pauli weights

**26 December correction.** The current replay checks the triplet Gram factors against a direct physical embedding and gives a local factor of 12/25, hence 1/250000 in the stability estimate. The original discovery log in `logs/rebuild.log` predates the correction. Use the revised `logs/replay.log` for the bound.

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

### Order-four ranks, 1 January 2027

Run [the two SageMath verifiers](../tasks/diophantine-septuple/c4-ranks/) and compare [the rank and pairing output](../tasks/diophantine-septuple/c4-ranks/check.log) and [the extra pair and isogeny](../tasks/diophantine-septuple/c4-ranks/lift16.log). A separate [GP check](../tasks/diophantine-septuple/c4-ranks/points.gp) confirms the two points and the rank at 1601. The geometric proof is in §§3–6. The rank of (730757, 855685) remains open. The [additional denominator check](../tasks/diophantine-septuple/c4-ranks/#a-denominator-check-after-v1) uses PARI/GP and a separate integer search in Python. It concerns three Kummer triples through denominator 50,000.

### Sparse directions, 1 January 2027

Use the [full archives and commands](../tasks/diophantine-septuple/order-three-directions/) for the class group and section checks. The [transcript](../tasks/diophantine-septuple/order-three-directions/checks.log) contains two core runs and a full replay of the 60,795,197 directions with 5,802 rank bounds. The compact supplement omits three large tables. Neither the analytic proof nor the open septuple question is decided by these computations.

### Genus-seven obstruction, 1 January 2027

Follow the [package instructions](../tasks/diophantine-septuple/order-three-1755/) to check SHA-256, extract all six directories and run `sh verify.sh full` in `case1725-2027-01-01` using SageMath 10.10 with SymPy and NumPy. Compare the [transcript](../tasks/diophantine-septuple/order-three-1755/checks.log). The two local enumerations share linear algebra. Earlier intervals have separate replays. No external peer review or Lean verification is claimed.

### Order-three product problem, 31 December 2026

See the [instructions](../tasks/diophantine-septuple/order-three-gap/) and [replay](../tasks/diophantine-septuple/order-three-gap/checks.log). From the package root run `sh verify.sh full` in a SageMath 10.10 environment with SymPy and NumPy. The shorter `sh verify.sh core` reuses the saved projection logs. The computation checks specific descents, local images, class numbers, divisor directions and degrees. The geometric argument and the imported results in rStation 309 are written inputs. No Lean formalization or external peer review is claimed.

### Independent square classes, 30 December 2026

See the [instructions](../tasks/diophantine-septuple/square-classes/) and [transcript](../tasks/diophantine-septuple/square-classes/checks.log). From the package root, use Python 3 for patterns.py and checks/anchor/section20.py, SymPy for fibres.py and the documented SageMath environment with C++17 for the full check. Run the separate shift scan at 2048. The 1538 all-height exclusions concern open loci at fixed parameters. The shifted calculation is bounded. The proof was checked with AI assistance. No external peer review or Lean formalization is claimed.

### Coupled diagonals, 30 December 2026

The [preprint](../tasks/diophantine-septuple/coupled-diagonals/coupled-diagonals.pdf) studies order-four orbits. Use Python 3.10 or later with assertions enabled. Run the final two commands in a SageMath environment with SymPy, cypari2 and GAP.

```sh
cd tasks/diophantine-septuple/coupled-diagonals
shasum -a 256 -c SHA256SUMS
python3 -B replay.py standard
python3 -B replay.py symbolic
python3 -B replay.py sage
```

The [nine checks](../tasks/diophantine-septuple/coupled-diagonals/checks.log) include independent local computations, a Hilbert symbol table, split two-descent and six auxiliary torsion and rank calculations. The derived lower bounds 11, 13 and 17 have the hypotheses of Theorem 10.1. Only a separate comparison in Section 8 assumes a preprint criterion. The exclusions are unconditional. See the [package](../tasks/diophantine-septuple/coupled-diagonals/) for the full scope and versions. No Lean formalization or external peer review is claimed.

### Joint ranks and norm classes, 29 December 2026

The [archived version and automated review](https://rstation.ai/problems/diophantine_septuple/papers/299/v1) record the original submission. The author’s copy clarifies odd exponents in the proof of Lemma 2.7. Both enumerations and all eleven short checks reproduce the archived results unchanged.

The [English preprint](../tasks/diophantine-septuple/sign-ranks/sign-ranks.pdf) and [programs](../tasks/diophantine-septuple/sign-ranks/) cover separate arithmetic results. From the repository root, use Python 3.10 or later with assertions enabled. The last command also requires SymPy.

```sh
cd tasks/diophantine-septuple/sign-ranks
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B verify.py --symbolic
```

Two enumerations give 192, 224, 224 and 240 for the four positions of the common class in Theorem 2.1. Dropping both restrictions on rank-one partitions gives 192, 222, 222 and 240. The sum counts six positions of a sufficient construction. The [short replay](../tasks/diophantine-septuple/sign-ranks/checks.log) also covers the fixed face, sign tables, determinant constants and the generic rank calculation. For the finite searches use the [separate instructions](../tasks/diophantine-septuple/sign-ranks/cycles/README.md) with gmpy2, C++17 and GMP. The paper records the arguments with no height cutoff. No Lean formalization or external peer review is claimed.

### Simultaneous descent, 29 December 2026

The [Russian preprint](../tasks/diophantine-septuple/joint-descent/joint-descent.pdf) is accompanied by [source, input data and logs](../tasks/diophantine-septuple/joint-descent/). From the repository root, use Python 3.10 or later with assertions enabled and a C++17 compiler with 128-bit integer support.

```sh
cd tasks/diophantine-septuple/joint-descent
shasum -a 256 -c SHA256SUMS
python3 -B family.py
python3 -B controls.py
python3 -B prior.py
python3 -B verify.py
python3 -B audit.py
```

The two enumeration programs agree on 113,326 rows and 3,005 coefficients. Four reduced lists survive the linked tests through 23. On restoring the 912 full lists, the checks at 3 and 7 leave 32 and then zero. Both programs use the same mathematical reduction and conic points. They do not verify the written argument in Lean or assume any theorem from GLn.

### Gaussian rotations, 29 December 2026

Run from the repository root with CPython 3.10 or later and a C++17 compiler supporting 128-bit integers. The first command checks the three-curve example with the Python standard library.

```sh
python3 -B tasks/diophantine-septuple/rotations/global/triangle.py
sh tasks/diophantine-septuple/rotations/replay.sh full
sh tasks/diophantine-septuple/rotations/anchors.sh
```

The [reproduction guide](../tasks/diophantine-septuple/rotations/#reproduction) separates the 67 local witnesses, 116 lists in the fourth-power support test, 625,755 planes in the sufficient construction and the further bounded search. Optional checks use SageMath 10.10 and Lean 4.36.0. The Lean file covers ten identities. The descents and enumeration are outside its scope.

### Small replacements in order-three orbits, 27 December 2026

From the repository root, use Python 3.10 or later, a C++17 compiler and shasum. Full mode also requires cypari2 and Lean 4.36.0. Set SAGE_PYTHON to the interpreter with cypari2 and LEAN to the pinned executable if they are outside the default path.

```sh
sh tasks/diophantine-septuple/small-replacements/verify.sh --full
```

The [reproduction guide](../tasks/diophantine-septuple/small-replacements/#reproduction) separates three modes. The full check recovered 355 triples from 74,119,371 pairs and repeated the root calculation in PARI with the extraneous factor retained. Separate code verified all 449 candidates and the [exclusion witnesses](../tasks/diophantine-septuple/small-replacements/witnesses.csv). The [axiom audit](../tasks/diophantine-septuple/small-replacements/lean.log) covers six subsidiary results. The elliptic-curve arguments, full enumeration and application of Faltings’ theorem are outside Lean.

### Four notes of 26 December 2026

Start in `tasks/diophantine-septuple/`. Use a POSIX shell and shasum for the manifests. The short mathematical checks need only Python 3.10 or later with assertions enabled. They cover the seven choices, the finite sign restrictions, the square-class counts and the genus-two design.

```sh
for dir in joint cross above114 height-gap
do
  (cd "$dir" && shasum -a 256 -c SHA256SUMS) || exit 1
done
sh joint/verify.sh --python-only
sh cross/verify.sh --general
python3 -B above114/code/covers.py
python3 -B above114/code/universal21.py
```

For the first three full runs, put [Lean 4.36.0](../tasks/diophantine-septuple/lean-toolchain) on PATH. Set `SAGE_PYTHON` to an interpreter containing SymPy and cypari2. The replay used Python 3.14.2 and a second interpreter with Python 3.13.18, SymPy 1.14.0, cypari2 2.2.9 and PARI 2.17.4. See the [census instructions](../tasks/diophantine-septuple/cross/#reproduce-the-results) and [external rank inputs](../tasks/diophantine-septuple/above114/#reproduction) for the original downloads and SHA-256 values. Supply absolute paths to the 109 v2 table, the 263 v1 archive and the unmodified verifier from its nested archive.

```sh
export SAGE_PYTHON=/path/to/python-with-sympy-and-cypari2
export LEAN="$(command -v lean)"
CSV=/path/to/sextuples.csv
RANK_ZIP=/path/to/263.zip
RANK_CHECK=/path/to/ctpairing/verify.py
sh joint/verify.sh
sh cross/verify.sh "$CSV"
sh above114/verify.sh "$CSV" "$RANK_ZIP" "$RANK_CHECK"
python3 -B above114/code/lift.py "$CSV" above114/code/examples.csv
```

- **[Seven midpoint covers](../tasks/diophantine-septuple/joint/).** The two enumerations gave the same fourteen minima. Lean checked [identities and signs](../tasks/diophantine-septuple/joint/lean.log) and [recovery with nonzero divisors](../tasks/diophantine-septuple/joint/recovery.log).
- **[Pair coverage](../tasks/diophantine-septuple/cross/).** Both computations agreed on all 4,388 rows. Assuming an extension, 899,073 of 921,480 markings have genus five. The separate [score check](../tasks/diophantine-septuple/cross/threshold.log) covers 877 partitions with and without a zero among the fixed pairs. [Lean](../tasks/diophantine-septuple/cross/cross-lean.log) checks recovery, algebraic identities and the bound of 114 under the stated cardinality assumptions.
- **[Genus-two covers](../tasks/diophantine-septuple/above114/).** For nonzero factors, the replay excluded unequal classes in all 43,880 splits into two triples and in 64,232 of the 65,820 splits into four and two. The last command returned `87849 21 37` for rational lifts, charts used and lifts with a vanishing factor. The [55 point-list calculations](../tasks/diophantine-septuple/above114/point-lists/SOURCES.md) use separate rank inputs. The driver checks three additional rank certificates and imports five other bounds from 263 v1. It does not reconstruct the upstream descent. [Lean](../tasks/diophantine-septuple/above114/code/lean.log) covers three algebraic statements and two finite split properties.

All four Lean files in the first three packages reproduced the supplied axiom reports. The only reported axioms are `propext`, `Classical.choice` and `Quot.sound`. The geometric arguments and the full rank computations remain outside Lean. The four notes are AI-assisted and have not undergone external peer review.

The [height gap](../tasks/diophantine-septuple/height-gap/#reproduction) uses a separate offline check. The replay used the second interpreter above with NumPy 2.5.5. The optional comparison with Flynn’s original formula files also passed for all three sets of duplication quartics. To repeat it, set `FLYNN` as explained in the package. Those files are external.

```sh
PYTHON="$SAGE_PYTHON" sh height-gap/verify.sh
```

The check reproduced [1,018 Jacobian orders](../tasks/diophantine-septuple/height-gap/checks/orders.log), [27,892 residue images and 121 logarithmic matrices](../tasks/diophantine-septuple/height-gap/checks/audit.log), the [three lower bounds](../tasks/diophantine-septuple/height-gap/checks/gap.log) and the [appendix tests](../tasks/diophantine-septuple/height-gap/checks/fourier.log). For S0836, S1007 and S3237 the exponents in the strict bound on the number of decimal digits are 111, 98 and 149 respectively. A separate check reran the [eight quadratic searches](../tasks/diophantine-septuple/height-gap/checks/quadratics.log) and verified the [saved graph-search results](../tasks/diophantine-septuple/height-gap/supplements/search/) with `classify.py` and `audit.py`. Neither experiment enters the height proof. This paper has no Lean formalization.

### Checks for the 24 December preprints

For the [catalogue corollary](../tasks/diophantine-septuple/interior-catalogue/), use the same CSV from paper 109 v2 as in the interior-pairs comparison. In `tasks/diophantine-septuple/interior-catalogue/` run `shasum -a 256 -c SHA256SUMS` and `SAGE_PYTHON=/path/to/sage/bin/python3 sh verify.sh /path/to/data/sextuples.csv`. Exact fractions and the SageMath group law give the same four rejected candidates in rows S1832 and S2614. This corollary has no Lean formalization.

For [Interior pairs](../tasks/diophantine-septuple/interior-pairs/), enter `tasks/diophantine-septuple/interior-pairs/` and run `shasum -a 256 -c SHA256SUMS`, `python3 -B orders.py`, `python3 -B six_pairs.py`, `lean Interior.lean` and `lean Orders.lean`. Lean 4.36.0 verifies [nine algebraic statements and four counts](../tasks/diophantine-septuple/interior-pairs/lean.log). The geometric arguments are written proofs. The [catalogue comparison](../tasks/diophantine-septuple/interior-pairs/#catalogue-comparison) gives the external input, commands and scope of the SageMath checks.

For the [addendum to Proposition 4](../tasks/diophantine-septuple/six-pairs/), enter `tasks/diophantine-septuple/six-pairs/` and run `shasum -a 256 -c SHA256SUMS`, `python3 -B six_pairs.py` and `lean SixPairs.lean`. The [six auxiliary statements](../tasks/diophantine-septuple/six-pairs/lean.log) include the central secant inequality. The geometry is a written proof. See the [reproduction instructions](../tasks/diophantine-septuple/six-pairs/#verification) for the optional 4,388-row check and three SageMath controls.

For the [N5 preprint](../tasks/diophantine-septuple/n5/), enter `tasks/diophantine-septuple/n5/` and run `shasum -a 256 -c SHA256SUMS` and `sh run.sh cover` with Python 3.10 or later. These commands suffice for the 60 marked cases. The full `sh run.sh all` additionally uses C++20 with GMP, cypari2 and Lean 4.36.0. The [recorded run](../tasks/diophantine-septuple/n5/checks.log) includes the four-cycle and complete-array checks, both numerator screens and the audit of fourteen auxiliary Lean statements. A [separate SageMath implementation](../tasks/diophantine-septuple/n5/audit/notes.txt) checks the marked cases. The full proof has no external peer review.

### Checks for the 22 December preprints

- [Prime divisors and the seventh element of a rational Diophantine tuple](../tasks/diophantine-septuple/prime-signs/) · 22 December 2026 · Unrefereed preprint. Run `python3 fetch_inputs.py`, then `sh run.sh` and `sh run-shared.sh` in the package. Python and GMP agree on both samples. Lean 4.36 checks selected identities and finite witnesses.
- [Audit of rStation 253 and 17 further sextuple exclusions](../tasks/diophantine-septuple/p253-audit/). Run `python3 fetch_inputs.py`, `python3 verify_tables.py` and `sh run.sh` in the package. Two Lean files check the final modular implications.

### Earlier packages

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
