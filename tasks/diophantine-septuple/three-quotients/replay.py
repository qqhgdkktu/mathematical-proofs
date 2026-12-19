"""Re-run the external certificate verifier in isolation. Exit 2 means zero pairing."""

from pathlib import Path
import tempfile
import gzip
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Assertions required.")
verifier = ROOT.parent / "unbounded/genus2/generator/vendor/verify.py"
with tempfile.TemporaryDirectory() as name:
    dst = Path(name)
    for label, upper in [("ct13j1", 4), ("ct13new", 3)]:
        for suffix in (".json", "_data.json"):
            f = label + suffix
            (dst / f).write_bytes(
                gzip.decompress((ROOT / "experiments" / (f + ".gz")).read_bytes())
            )
        proc = subprocess.run(
            [sys.executable, "-B", str(verifier), str(dst / (label + ".json"))],
            capture_output=True,
            text=True,
        )
        if (
            proc.returncode != 2
            or f"PASS status=NO_INFORMATION ct_rank=0 rank_upper={upper}"
            not in proc.stdout
        ):
            raise RuntimeError(proc.stderr + proc.stdout)
        for line in proc.stdout.splitlines():
            print(line.split("  utc=")[0])
