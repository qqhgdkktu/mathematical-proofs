"""Verification entry point for the permutation-averaged channel preprint."""

import os
import runpy
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable Python assertions for the verification suite")
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

for filename in (
    "triplet_check.py",
    "triple_check.py",
    "physical.py",
    "asymmetry_check.py",
):
    runpy.run_path(str(Path(__file__).with_name(filename)), run_name="__main__")
print("PASS broadcast")
