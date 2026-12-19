"""Cross-check V15 with the unmodified SageMath verifier from Paper 225."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def run():
    from sage.all import QQ, EllipticCurve

    E = EllipticCurve([0, 601, 0, -4469256, 2857971600])
    P, S = E(0, 53460), E(1296, 15876)
    t = [(15 * P + j * S)[0] / 1485 for j in range(3)]
    values = [t[1], -QQ(55) / 36, -QQ(27) / 20, t[2], QQ(5) / 9, t[0]]
    packet = json.loads((ROOT / "packets/15-0.json").read_text())
    packet["roots"] = [packet["roots"][i] for i in [2, 0, 1, 4, 3]]
    packet["T"] = list(map(str, values))
    with tempfile.TemporaryDirectory() as name:
        d = Path(name)
        (d / "packet.json").write_text(json.dumps(packet))
        (d / "mu.json").write_bytes((ROOT / "v15/mu.json").read_bytes())
        (d / "T.csv").write_text("V15," + " ".join(packet["T"]) + "\n")
        check = ROOT.parent / "quadratic3457/mumford_check.py"
        subprocess.run([sys.executable, "-B", str(check), str(d), "71"], check=True)


if __name__ == "__main__":
    run()
