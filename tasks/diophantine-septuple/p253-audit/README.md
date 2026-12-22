# Two genus-two quotients and the extension of rational Diophantine sextuples

**Mikita Aharodni, 22 December 2026** · [Preprint (PDF)](paired-heights.pdf) · [LaTeX](paired-heights.tex) · [Русское описание](README.ru.md)

We certify that 17 further rational Diophantine sextuples in the low-height census of [rStation 253 v1](https://rstation.ai/problems/diophantine_septuple/papers/253/v1) cannot be extended by a seventh distinct nonzero rational. The audit reproduces all 23 exclusions in that article. This accounts for 40 of the 72 selected rows. The remaining 32 rows and the general existence of a rational Diophantine septuple, or rational (D(1)) 7-tuple, remain open here.

For six distinct nonzero rationals (t_i) with all (1+t_it_j) rational squares, a seventh entry (x) must make each (1+t_ix) a rational square. Signs may vary and zero is allowed as a square. The proof shows (x=0) is the only simultaneous solution on the forty specified sextuples. The height cutoff selects the original sextuples and imposes no bound on (x).

- Fourteen cases compare quadratic heights on two rank-two genus-two Jacobians sharing the parameter (x). The common denominator contribution cancels, leaving finitely many local correction vectors and a difference of derivatives.
- One case compares a rank-one elliptic curve with a genus-two Jacobian. The elliptic base point has order six.
- Two cases use new rank-one certificates and a Mordell–Weil sieve.
- The check of article 253 distinguishes the 576 finite descent-support occurrences in its Table 2 from the 604 used for its Cassels–Tate calculations.

The [complete ledger](cases.csv) uses the identifiers of [rStation 109 v2](https://rstation.ai/problems/diophantine_septuple/papers/109/v2). The written proof and its checks are computer-assisted. Lean verifies two final modular implications. The rank, height and local completeness arguments are outside the Lean files. AI contributed to the research, computation, checking and drafting. This version has no external human review.

## Reproduce

Run from this directory. The primary check uses Python 3.11 or newer with assertions enabled and `curl` for the upstream inputs. The computations were tested with Python 3.14.2.

```sh
shasum -a 256 -c SHA256SUMS
python3 fetch_inputs.py
python3 verify_tables.py
sh run.sh
python3 pair-review/all_cases.py | cmp - logs/cantor.log
```

The [input fetcher](fetch_inputs.py) checks SHA-256 before copying specific members from the original rStation supplements for 109 v2 and 253 v1. It also checks the two original formula files from [Flynn's Kummer collection](https://people.maths.ox.ac.uk/flynn/genus2/kummer/). These upstream files are fetched directly from their publishers. The original software from 253 is not needed for the primary checks. It is required for the optional reproduction of the generator, as described in the [Cassels–Tate audit](ct-audit/AUDIT.md).

Expected evidence is the final line `All primary checks passed.` and 17 matching Cantor traces. The [full-curve audit](fullcurve/AUDIT.md) describes the optional C++17 replay of 3,320 constraints. The [finite checks](logs/reconcile.log) verify the rank bounds obtained from additional points. PARI 2.17.4 and cypari2 are needed only to rerun the exploratory point searches. Compile [TorsionSlope.lean](TorsionSlope.lean) and [QuadraticDigit.lean](QuadraticDigit.lean) with Lean 4.36.0 to reproduce the two modular proofs and their axiom reports.

```sh
python3 fullcurve/archive.py sup
lean TorsionSlope.lean
lean QuadraticDigit.lean
```
