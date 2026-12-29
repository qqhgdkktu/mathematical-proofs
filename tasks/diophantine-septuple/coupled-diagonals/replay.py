"""Run from the package directory without optimization. See README.md."""
from pathlib import Path
import subprocess
import sys

groups = {
    "standard": ("certificates", "family", "three", "fixed"),
    "symbolic": ("check", "single", "ranks"),
    "sage": ("sage_audit", "sage_hilbert"),
}
if len(sys.argv) > 2 or (len(sys.argv) == 2 and sys.argv[1] not in groups):
    raise SystemExit("usage: python3 -B replay.py [standard|symbolic|sage]")
for name in sys.argv[1:] or list(groups):
    for stem in groups[name]:
        if not __debug__:
            raise RuntimeError("Run without -O")
        print("RUN", stem+".py", flush=True)
        subprocess.run([sys.executable, "-B", stem+".py"],
                       cwd=Path(__file__).resolve().parent, check=True)
        print("PASS", stem+".py", flush=True)
