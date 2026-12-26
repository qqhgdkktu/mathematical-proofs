"""Reproduce the upstream inputs from their original public archives.

Only explicitly named members are copied. The upstream inputs remain under
the terms of their respective publishers.
"""

import hashlib
import io
from pathlib import Path
import subprocess
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
API = "https://rstation.ai/api/v1/papers/diophantine_septuple_"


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
            write("data/" + Path(path).name, source.read(path))

if __name__ == "__main__":
    main()
