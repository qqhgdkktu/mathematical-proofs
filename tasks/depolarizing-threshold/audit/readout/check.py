"""Reproduce the exact and numerical checks from the readout note."""

import os
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import bell
import dense
import exact
import ppt
from sharp_check import bracket, passes


def main():
    exact.run()
    for b in range(2, 21):
        lo, hi = bracket(b, 22)
        scale = 5**b
        assert (
            Q(6, 100)
            < (Q(1, 4) - Q(hi)) * scale
            < (Q(1, 4) - Q(lo)) * scale
            < Q(72, 1000)
        )
        low_endpoint = Q(1, 4) - Q(6, 100 * scale)
        assert passes(Q(3, 1) / low_endpoint - 3, b)
        print(f"PASS exact {lo} < q_{b} <= {hi}")
    bell.run()
    ppt.run()
    dense.run()
    print("PASS readout local checks. The analytic proofs and C11 are separate.")


if __name__ == "__main__":
    main()
