# Verification guide

| Mark | Lean coverage |
| --- | --- |
| ✅ | Lean verifies the complete stated result. |
| 🟢 | The proof relies on computer-assisted checks and has partial Lean coverage. |
| 🟡 | Lean verifies selected statements or proof steps. |
| ⬜ | No Lean formalization is available. |

Record proof scope, formalization, reproducibility, independent mathematical review, and external peer review separately. A finite check covers its documented range. A conditional Lean theorem retains its stated hypotheses.

## Research checks added on 29 December 2026

These five packages have internal AI-assisted review. None claims a Lean proof or external peer review. Run the following from the repository root with Python 3.11 or later. Only the last command needs an extra package, SymPy 1.14.0.

```sh
python3 -B tasks/equational-20911/check.py
python3 -B tasks/erdos-769/check.py
python3 -B tasks/erdos-769/controls.py
python3 -B tasks/tree-balance/check.py
python3 -B tasks/brinkmann-pp-waves/verify.py
```

- [Translation groups](../tasks/equational-20911/) uses the written proof for general orders. The checks exercise small loops and permutations of the alternating group on five letters.
- [Cube sections](../tasks/erdos-769/) has 92 local witnesses. The optional comparison uses Ivaj’s pinned source inventories. The later global enumeration was not rerun here.
- [Tree balance](../tasks/tree-balance/) compares the joint distribution with all 4,012 shapes through 14 leaves. Backward extrapolation checks the additional minus endpoint for offsets 3, 5, 6 and 7. See the [proof and comparison with the earlier ranges](../tasks/tree-balance/proof.md) for the general argument.
- [Plane waves](../tasks/brinkmann-pp-waves/) checks curvature and the Euler–Lagrange equations, including the zero-amplitude limit.

## Rainbow bicliques, Erdős 811

Follow the [fifteen-class replay](../tasks/erdos-tuza-rainbow-k24/fifteen.md#reproduction-and-scope) with C++17 and Python 3.10 or later. Compare all 52 lines. Both implementations give the same maximum of eight against a required ten. The [example test](../tasks/erdos-tuza-rainbow-k24/fifteen_example.py) checks three graph sizes and deliberately breaks one edge at each size.

The two programs share the written reduction. The case with two large classes uses the [earlier proof](https://github.com/1337isnot1337/solved-conjectures/blob/27158282c228bb6dd2e0ee0bf11b16065a71d26a/research/erdos-tuza-rainbow-k24/two-full.md) and its [separate checker](https://github.com/1337isnot1337/solved-conjectures/blob/27158282c228bb6dd2e0ee0bf11b16065a71d26a/research/erdos-tuza-rainbow-k24/two_full.py). No Lean proof or external referee report is claimed.

## Strong edge coloring

Follow the [Ore-degree eight replay](../tasks/erdos-nesetril/ORE-EIGHT.md#reproduction-and-limits) with a C++20 compiler and Python. The two anchor runs cover 2,308,340 and 4,478,779 neighborhoods. The Python count checks the enumeration totals separately. The written argument transfers the finite test to arbitrary host size.

For degree five, compile and run [check_58.cpp](../tasks/erdos-nesetril/check_58.cpp) as in the [replay instructions](../tasks/erdos-nesetril/RESTRICTIONS.md#replay-and-scope). The exact inequalities exclude 429 support cases. The other 16 lead to 3,358,049 search leaves, including repetitions. The program checks the finite part of the proof.

Then follow the [deletion theorem replay](../tasks/erdos-nesetril/LAYERS.md#replay). The [C++20 enumerator](../tasks/erdos-nesetril/enumerate_layers.cpp) and [Python checker](../tasks/erdos-nesetril/check_layers.py) check local clique bounds on 15,118 models with repetitions. The coverage, critical graph and low-edge arguments are written proofs awaiting independent review.

Run `python3 -I -B tasks/erdos-nesetril/verify_pairs.py` from the repository root. The [reproduction guide](../tasks/erdos-nesetril/#reproduction) covers 12,468 cases, negative controls and a separate comparison with the original search. The graph reduction awaits independent review. There is no Lean verification.

## Majority choice in digraphs

Run `python3 -I -B tasks/majority-three-coloring/check_capacity_repair.py` from the repository root. The [reproduction guide](../tasks/majority-three-coloring/#reproduction) gives the expected 3,911 comparisons, a second implementation and exhaustive tests on selected small systems. The [proof](../tasks/majority-three-coloring/CAPACITY-REPAIR.md) has no Lean formalization or independent mathematical review.

For the [arbitrary-order results](../tasks/majority-three-coloring/OVERLAP.md), follow the [five Python checks](../tasks/majority-three-coloring/OVERLAP.md#reproducible-checks-and-scope). These reproduce the probability bounds, a repair obstruction and small examples. The written arguments await independent review.

## SubsetConnectivity

From the repository root, run `sh tasks/tree-covers/check.sh python` with Python 3.10 or later. To build the formal proofs, run `sh tasks/tree-covers/check.sh lean` with the pinned Lean toolchain. The [problem page](../tasks/tree-covers/) documents the compiler requirements and separate finite search.

The [Lean guide](../tasks/tree-covers/lean/README.md) identifies the proved upper bound and formalized lower-bound components. The [finite search](../tasks/tree-covers/search/README.md) and its [second implementation](../tasks/tree-covers/checks/independent.md) treat the nine-vertex case. The [written proof](../tasks/tree-covers/proof/proof.md) contains the general topology argument. The preprint reports AI-assisted review.

## Gyárfás–Lehel tree packing

From the repository root, run `python3 -I -B tasks/gyarfas-lehel/check_caterpillars.py`. The [reproduction guide](../tasks/gyarfas-lehel/#reproduction) includes boundary tests, a second implementation in C++20 and the separate Fishburn comparison. The C++ program checks all 682,301 eligible ordered profiles through n = 22. Both implementations come from the same Codex session.

The [written argument](../tasks/gyarfas-lehel/CATERPILLARS.md) proposes a sufficient condition for all orders. It has no Lean formalization or independent mathematical review.

## Qubit depolarizing channel (C11)

From `tasks/depolarizing-threshold/`, run `python3 audit/run_cover.py --primary` with Python 3.12 and a C++17 compiler supporting signed 128-bit integers. The [audit](../tasks/depolarizing-threshold/COVER-AUDIT.md) documents the full run, including the second implementation and rounding bounds. See the [reproduction guide](../tasks/depolarizing-threshold/README.md#reproduction) for dependencies and commands for the earlier notes.

The [Lean coverage table](../tasks/depolarizing-threshold/README.md#lean-statements-and-scope) lists the formalized statements and the arguments that remain outside Lean. The finite computations concern the three-use test. The general capacity threshold remains open. The audit documents AI-assisted review.

## Triangular pairs with split prime factors

From the repository root, run `python3 -I -B tasks/triangular-split/check_split.py` and `python3 -I -B tasks/triangular-split/check_periods.py`. Both use the Python standard library. The first checks six certificates and two exceptional triples. The second reproduces the period counts by enumerating reduced Pell representatives. Exactly 58 of the 146 split primes up to 2000 force divisibility. See the [reproduction guide](../tasks/triangular-split/#reproduction) for the separate direct tests.

The [density argument](../tasks/triangular-split/SPLIT.md) has a [written AI review](https://github.com/1337isnot1337/solved-conjectures/pull/2405#issuecomment-7724909148). Its conclusion about quadruples also uses the cited two-entry obstruction.

The [height argument](../tasks/triangular-split/height/HEIGHT.md) studies a different question. Follow the [reproduction commands](../tasks/triangular-split/height/README.md#reproduction) to generate and verify the integer receipt for all 999 odd parameters from 3 to 1999. The [audit](../tasks/triangular-split/height/AUDIT.md) separates the 915 middle cases from the 48 small cases and records both the direct scan and the failure tests. The range proof depends on the analytic bounds as well as the programs. This new argument has no independent review. Neither note has been formalized in Lean.

## Rational Diophantine septuples

The [composite comparison](../tasks/diophantine-septuple/composite-hypotenuses/) has no Lean formalization. Run `sh verify.sh` inside `tasks/diophantine-septuple/composite-hypotenuses/` with Python 3.10 or later and PARI/GP 2.17.4. This repeats the finite census, 714 composite dimension checks and 152 rank bounds on the original models. It reuses the prime tables. The general proof is in [Sections 1–3](../tasks/diophantine-septuple/composite-hypotenuses/composite.pdf).

The [prime-hypotenuse note](../tasks/diophantine-septuple/prime-hypotenuse/) has a separate verifier. Run these commands from the repository root with SageMath 10.10, SymPy and PARI/GP 2.17.4 on the path. Set `SAGE_PYTHON` to the Python interpreter in that Sage environment.

```sh
cd tasks/diophantine-septuple/prime-hypotenuse
shasum -a 256 -c SHA256SUMS
sh verify.sh quick
sh verify.sh all
```

The quick check uses standard Python and verifies the local computations and data filters. The full check repeats the 2,811 rank-zero bounds on minimal models and checks the auxiliary torsion bounds. The optional `sh verify.sh rescan` regenerates the rank table for 4,783 prime hypotenuses. These computations use PARI and include no Lean proof.

The quick check also verifies the [appendix certificates](../tasks/diophantine-septuple/prime-hypotenuse/appendix/) and counts the union of the tables. The combined counts are 189 distinct triples with three certified rank-zero curves and 148 with four. From the same directory, run the two independent checks below to reproduce the additional scan and all 460 rank intervals.

```sh
"$SAGE_PYTHON" appendix/reproduce.py rescan
"$SAGE_PYTHON" appendix/reproduce.py ranks
```

The first command scans 0 ≤ k < 4,000,000 and recovers 114 examples. The second includes the two-parameter example. The local arguments, specialization theorem and conditional infinitude proof are given in the paper.

For the unconditional bound of 50 in Appendix G, the quick check runs [sieve_checks.py](../tasks/diophantine-septuple/prime-hypotenuse/appendix/sieve_checks.py). It enumerates marked directions at 666 primes through 5,000 and verifies the rational inequalities in the sieve. The estimates for prime ideals and character sums are analytic arguments in the paper.

The [orbit papers](../tasks/diophantine-septuple/#elliptic-orbits-and-rank-jumps) share inputs. Keep their directories together. With SageMath 10.10, Python and Lean 4.36.0 configured as in the [reproduction guide](../tasks/diophantine-septuple/nine-ranks/), run the following from `tasks/diophantine-septuple/`.

~~~sh
set -e
sh genus-one/verify.sh
for d in three-quotients quartic13 rank13 exact13 orbit-rank nine-ranks
do
  sh "$d/verify.sh" all
done
~~~

The [genus-one note](../tasks/diophantine-septuple/genus-one/) reviews the existing classification in rStation [20 v2](https://rstation.ai/problems/diophantine_septuple/papers/20/v2) and [21 v4](https://rstation.ai/problems/diophantine_septuple/papers/21/v4). Its Lean checks cover algebra and the integer reduction only. The geometric argument and density alternative are written proofs.

Each script compares computed results with stored records. The [index 13 audit](../tasks/diophantine-septuple/exact13/REVIEW.md) separates the arithmetic checks from formal implications. The optional full census requires an external CSV. See the reproduction guide for its source and checksum.

From `tasks/diophantine-septuple/`, run `sh verify-s3457.sh quick` or `sh verify-s3457.sh full`. The latter requires a SageMath 10.10 Python and Lean 4.36.0. Set `SAGE_PYTHON` and `LEAN` if needed. The [height comparison](../tasks/diophantine-septuple/quadratic3457/) can be checked separately with `sh quadratic3457/verify.sh full`. See its [audit](../tasks/diophantine-septuple/quadratic3457/AUDIT.md) for shared inputs and the scope of Lean, which checks the final congruences given the numerical data. The [octic computation](../tasks/diophantine-septuple/ideals3457/) and [norm lifts](../tasks/diophantine-septuple/lift00/) are independent of this proof.

Run the following inside `tasks/diophantine-septuple/` with Python 3.10 or later and pypdf. These commands exercise the input checker and validate the publication files.

```sh
python3 -m unittest discover -s tests -v
python3 report/check_collection.py
python3 report/check_manuscripts.py
python3 report/check_extensions.py
```

For the signed coefficient table in the Konavle paper, run `python3 konavle/check_paper.py` with pypdf 6.21.4 and fonttools 4.69.1. In the migration check pypdf 6.13.2 decoded the Type 1 minus glyph as a null character, causing a failed comparison. Version 6.21.4 reproduced all 16 signed coefficients from the certificate without changing the manuscript.

For the arithmetic use SageMath 10.10 with PARI 2.17.4 and Lean 4.36.0. The [Konavle driver](../tasks/diophantine-septuple/konavle/#reproduction) also needs a C++17 compiler and a pinned external archive. Run `sh unbounded/verify.sh` and `sh rank3457/verify.sh` for the [66 exclusions](../tasks/diophantine-septuple/unbounded/VERIFICATION.md) and [S3457](../tasks/diophantine-septuple/rank3457/AUDIT.md). Each accepts an output directory. Set `SAGE_PYTHON` to a Sage-enabled Python and `LEAN` to the Lean executable when needed.

For the [S3457 working paper](../tasks/diophantine-septuple/torsion3457/orbits.pdf), enter `torsion3457/`, run `shasum -a 256 -c SHA256SUMS` and then `sh verify.sh full` with SageMath 10.10 and Lean 4.36.0 on PATH. The [full run](../tasks/diophantine-septuple/torsion3457/logs/full.txt) includes the three lifting certificates, a negative control and independent checks of the local directions. The [audit](../tasks/diophantine-septuple/torsion3457/AUDIT.md) specifies the seven Lean statements and the geometric assumptions. Use `sh verify.sh core` for Python 3.11+ and C++17 alone.

For the [eight-descent](../tasks/diophantine-septuple/mixed3457/), use `sh mixed3457/verify.sh` with a Sage-enabled Python and Lean 4.36.0. The [audit](../tasks/diophantine-septuple/mixed3457/AUDIT.md) describes the two local evaluations, support checks and six subsidiary Lean results. The [recorded run](../tasks/diophantine-septuple/mixed3457/logs/full.txt) gives global sign +1. For the [forcing-prime supplement](../tasks/diophantine-septuple/mixed3457/FORCING.md) alone use `python3 mixed3457/ceiling.py` and `python3 mixed3457/forcing_check.py` with Python 3.10 or later.

For the [orbit family](../tasks/diophantine-septuple/density3457/) run `sh density3457/verify.sh` with the same tools. The [log](../tasks/diophantine-septuple/density3457/logs/checks.txt) covers the prime cutoffs, 128 square classes, independent field checks and axiom reports for 16 auxiliary Lean statements. The density argument also uses written proofs. For the [multinorm calculation](../tasks/diophantine-septuple/higher3457/) put the SageMath bin directory first on PATH and run `sh higher3457/check.sh`. Compare the [audit log](../tasks/diophantine-septuple/higher3457/logs/audit.txt). The separate [replay](../tasks/diophantine-septuple/higher3457/#verification) regenerates the data. The [archive](../tasks/diophantine-septuple/density3457/S3457-2026-12-15.zip?raw=1) bundles both calculations with the required earlier inputs. Its SHA-256 is `9ce70ae69467e140cd77dd5fd47e00a646b012aa7292e7b2dd896fa3a930bdce`.

For [septuples through a fixed triple](../tasks/diophantine-septuple/fixed-triple/) run `sh fixed-triple/verify.sh` with Python 3.10+ and Lean 4.36.0. The [record](../tasks/diophantine-septuple/fixed-triple/logs/verification.txt) covers the earlier 1,511 lifts, eight exact duplications, the numerical inequalities and 11 subsidiary Lean results. The [surface hypothesis and height comparison](../tasks/diophantine-septuple/fixed-triple/SOURCES.md) are distinguished from the checks.

For the [shifted lift](../tasks/diophantine-septuple/sixteen3457/), use `sh sixteen3457/check.sh` with SageMath 10.10 first on PATH. The [log](../tasks/diophantine-septuple/sixteen3457/logs/check.txt) includes two evaluations at 77 places, seven model hashes, 112 conic identities, local Hilbert-symbol tests and 672 coordinate-section obstructions. The next Cassels–Tate pairing is not among the outputs. [Reproduction and model archive](../tasks/diophantine-septuple/sixteen3457/#reproduction)

For [norm lifts](../tasks/diophantine-septuple/tower3457/) and the [global pairing](../tasks/diophantine-septuple/global3457/#reproduction), run `python3 -B tower3457/verify.py`, `python3 -B tower3457/projectors/run.py`, `python3 -B global3457/table.py` and `python3 -B global3457/support.py`. With SageMath 10.10 run `python3 -B global3457/replay.py audit` and `python3 -B global3457/replay.py characters`. The [audit](../tasks/diophantine-septuple/global3457/logs/audit.txt) includes the second summation. The [Lean record](../tasks/diophantine-septuple/global3457/logs/lean.txt) covers the reduced ledger and the group argument with explicit hypotheses. It excludes the construction of the coverings and the local evaluations.

For the [relative covers](../tasks/diophantine-septuple/lift3457/) run the six commands in Section 2 of that directory with SageMath 10.10 and Lean 4.36.0. Two eliminations give dimension 155 before quotienting. The [independent evaluation at 47](../tasks/diophantine-septuple/lift3457/logs/direct47.txt) tests all 2,048 shifted embeddings. The Lean file checks only the three supplied finite kernels. Section 3 describes the longer reconstructions, which were run with the two digest-checked transition files.

For the [quadratic field and support bounds](../tasks/diophantine-septuple/divisor3457/) use SageMath 10.10 and C++17. From that directory run `sh verify.sh`, `python3 -B field_replay.py` and `lean -j1 Field.lean`. The [first run](../tasks/diophantine-septuple/divisor3457/audit.log) tests the C++ field enumeration, the four twist rows and the support ledger. The [GMP enumeration](../tasks/diophantine-septuple/divisor3457/field-replay.log) reproduces all 521 hits. Lean verifies the dyadic discriminant implication with explicit hypotheses. The longer support search was run in two parts with six selected masks repeated separately. Use `sh verify.sh full` to regenerate the complete support ledger.

The [sign computation](../tasks/diophantine-septuple/sign3457/#checking-the-calculation) uses SageMath 10.10 and Lean 4.36.0. Two runs of `replay.py`, one with `--extra 57`, give the same [record](../tasks/diophantine-septuple/sign3457/replay.log). Six original rows are evaluated directly. The two dyadic values follow from substitute rows and existence of a soluble orbit. Run `python3 -B verify_rows.py` and `lean -j1 Orbit.lean` for the ledger checks and the finite conclusions.

In [point3457](../tasks/diophantine-septuple/point3457/) run `sh verify.sh` for two arithmetic checks, positive and negative controls and Lean verification of the seven finite contradictions. In [fibres3457](../tasks/diophantine-septuple/fibres3457/) run `python3 -B middle.py` and `python3 -B targets.py` for the quadratic factors and local norm witnesses. Each directory includes SHA-256 checksums. The arithmetic geometry, local calculations and gluing argument are outside Lean. The next Cassels–Tate pairing has not been evaluated.

For the [degree-512 models](../tasks/diophantine-septuple/upper3457/#reproduction) run `sh verify.sh quick` inside `upper3457/` for the two modular obstructions, the gluing ranks and the Lean checks. Use `sh verify.sh full` with SageMath 10.10 and Lean 4.36.0 to include both exact norm calculations, the finite-field products, two passes on the selected completions, 2,112 transport identities and regeneration of the archived inputs. The [combined rows](../tasks/diophantine-septuple/upper3457/combined.log) give ranks 396 and 400. Lean checks the supplied sums of rows. The [axiom report](../tasks/diophantine-septuple/upper3457/combined-lean.log) lists only propositional extensionality.

The [formal guide](../tasks/diophantine-septuple/formal/) and [Konavle review](../tasks/diophantine-septuple/konavle/review.md) distinguish the Lean statements from geometric and computational inputs. The classification and rank bounds have AI-assisted checks. External peer review is not claimed.
