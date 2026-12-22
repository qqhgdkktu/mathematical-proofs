Quadratic thresholds for four and five uses of the qubit depolarizing channel
Mikita Aharodni, 21 December 2026

Verification from this directory, in an isolated Python 3.12 environment
with a C++17 compiler named c++ that supports __int128 on macOS or Linux.
Keep assertions enabled. Use the default mode for integer dot products.

    shasum -a 256 -c SHA256SUMS
    python -m pip install -r requirements.txt
    python -B endpoint/check.py
    python -B swap_rank.py endpoint
    python -B check.py
    python -B six/examples.py

Sections 2 to 7. Check the last lines for FINITE CHECKS FOR THE ENDPOINT PASS
and ALL CHECKS PASS. The extra permutation test reports 21 independent
tangents. The endpoint directory contains the data for the exact correction
argument. Its separate checksum file is relative to that directory.

Sections 8 to 10. The five-use check reconstructs the multiplier and the
remainder, tests all five matrices, checks the rational noise transfer and
compares the two contraction orders. Its final line must read
    Exact certificate and alternate contractions agree
Optional diagnostics are python -B physical.py and python -B shells.py.
Only the supplied certificate data are needed. The numerical search that
suggested them is not required for the proof.

Section 11. The six-use check runs through four integer rays with one full
enclosure and six deletion upper bounds each. Only these four fixed inputs
are tested. The interval routines in six/interval.py are library functions.

Any exception, assertion failure or interrupted execution is inconclusive.
An exit status of zero certifies only the finite tests described in the
paper. The analytic arguments in the paper must also be checked.
