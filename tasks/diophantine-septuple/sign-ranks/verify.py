"""Replay the small certificates from any working directory.

Python 3.10+ without -O. Use --symbolic to include the SymPy identities.
For the two larger searches follow cycles/README.md separately.
"""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STANDARD = (
    "rank/joint_rank.py", "audit.py", "rank/check_points.py",
    "rank/check_face.py", "signs/pairs.py", "signs/triples.py",
    "geometry/check.py", "cycles/cycles_rank.py", "cycles/cycles_witness.py",
)
SYMBOLIC = ("cycles/cycles_id.py", "cycles/tangent.py")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbolic", action="store_true", help="include SymPy identities")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for script in STANDARD + (SYMBOLIC if args.symbolic else ()):
        print("RUN", script, flush=True)
        subprocess.run([sys.executable, "-B", script], cwd=ROOT, check=True)
        print("PASS", script, flush=True)
    print("Certificates passed. The proofs and search limits are in sign-ranks.pdf.")


if __name__ == "__main__":
    main()
