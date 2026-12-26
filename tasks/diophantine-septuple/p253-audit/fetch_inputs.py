"""Reproduce the upstream inputs from their original public archives.

Only explicitly named members are copied. The upstream inputs remain under
the terms of their respective publishers.
"""

import hashlib
import io
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
API = "https://rstation.ai/api/v1/papers/diophantine_septuple_"
FLYNN = "https://people.maths.ox.ac.uk/flynn/genus2/kummer/"


def read(url, expected, limit=3_000_000):
    data = subprocess.check_output(
        [
            "curl",
            "--fail",
            "--silent",
            "--show-error",
            "--location",
            "--max-time",
            "35",
            "--max-filesize",
            str(limit),
            url,
        ]
    )
    if len(data) > limit or hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected data at {url}")
    return data


def write(name, data):
    path = ROOT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() != data:
        raise ValueError(f"Existing input differs: {name}")
    path.write_bytes(data)


def archive(version, digest):
    return ZipFile(io.BytesIO(read(API + version + "/supplement", digest)))


def main():
    with archive(
        "109/versions/2",
        "6f04da4d1d453581fb2df87d08b54d764675e0265830cd18ccd31664f020fb27",
    ) as source:
        for path in ["census/cxsweep_final.csv", "data/sextuples.csv"]:
            write("census/" + Path(path).name, source.read(path))
    with archive(
        "253/versions/1",
        "4c60d0bc0324a673504e4226d7ebb3bec9c03b198c35d44885a1f7cd47e1831c",
    ) as source:
        for path in [
            "rows.json",
            "evidence/certificates.tar.xz",
            "closure/constraints_all.tar.xz",
            "closure/closure_outputs.tar.xz",
        ]:
            write("sup/" + path, source.read(path))
        entries = json.loads(source.read("selection_ledger.json"))["selected_rows"]
        trimmed = [
            {key: row[key] for key in ["id", "entries", "height", "ct_status"]}
            for row in entries
        ]
        if trimmed != json.loads((ROOT / "rows.json").read_text()):
            raise ValueError("Selected rows differ from the original ledger")
        write(
            "sup/selection_ledger.json",
            json.dumps({"selected_rows": trimmed}, indent=1).encode() + b"\n",
        )
    for filename, digest in {
        "biquadratic.forms": "1dec887c5a72fbc91da45349b7b0e6d84d619ec517ca7e7e1b8b910db585b94c",
        "duplication": "4dde56dc9098fe0e3f7252f48f955411d198d8df551a422cf9427197bcaab8e8",
    }.items():
        write("flynn/flynn." + filename, read(FLYNN + filename, digest))
    print("All upstream inputs match their recorded SHA-256 digests.")


if __name__ == "__main__":
    main()
