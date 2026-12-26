"""Regression checks for the finite certificate. Run with python3 -B test_verify_pairs.py."""
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from verify_pairs import PALETTES, cases, charge, coefficients, excludes, pair_types, verify


class ReplayTests(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).with_name("certificates.jsonl")
        self.data = [json.loads(line) for line in path.read_text().splitlines()]

    def test_strict_cutoffs(self):
        self.assertEqual(len(PALETTES), 9)
        self.assertEqual(sum(len(list(cases(d, k))) for d, k in enumerate(PALETTES, 7)), 12468)
        self.assertEqual(next(cases(7, 68)), (36, 11, 22))
        self.assertEqual(list(cases(15, 326))[-1], (150, 300, 2060))
        # Equality cannot rule out a case.
        self.assertFalse(excludes((1, 0, lambda r, n, m: 4), 7, 36, 11, 22))

    def test_double_count(self):
        # The four-clique in proof.md. Each of three partners has a=b=z=c=2.
        self.assertIn((3, 3, 1, 1, 2, 2, 2, 2), pair_types(7, 16))
        self.assertEqual(3*charge(7, 16, 1, 2, 2), 2*3*15)
        self.assertGreater(3*2*(2+14), 2*3*15)

    def test_invalid_prices(self):
        cert = next(c for c in self.data if c["d"] == 7)
        for value in (-1, 0.5, True):
            with self.subTest(value=value), self.assertRaises(ValueError):
                cert["rows"][0][1] = value
                coefficients(7, 16, cert)
        cert["rows"][0][1] = 0
        cert["paths"].append([1, 1, 1, 1])
        with self.assertRaises(ValueError):
            coefficients(7, 16, cert)

    def test_missing_degree(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "incomplete.jsonl"
            p.write_text("".join(json.dumps(c)+"\n" for c in self.data if c["d"] != 7))
            with self.assertRaisesRegex(ArithmeticError, "uncovered d=7 k=68 n=36 m=11"):
                verify(p)


if __name__ == "__main__":
    unittest.main()
