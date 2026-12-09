"""Behavioral smoke tests; the independent exact corpus is the main audit."""
import json
import math
from pathlib import Path
import subprocess
import sys
import unittest

from shortestpath import NumericalDegeneracyError, solve

ROOT = Path(__file__).resolve().parents[1]


class PrototypeTests(unittest.TestCase):
    def test_two_road_exact_reference(self):
        result = solve([(3, -4, 0), (3, 4, 3)], (0, 0), (1, 0))
        self.assertAlmostEqual(result["distance"], 1.25, places=12)
        self.assertFalse(result["certified"])
        self.assertAlmostEqual(sum(math.dist(a, b) for a, b in
                                   zip(result["path"], result["path"][1:])), 1.25, places=12)

    def test_shared_road(self):
        self.assertAlmostEqual(solve([(0, 1, 0)], (0, 0), (3, 0))["distance"], 3)

    def test_near_parallel_is_not_false_disconnected(self):
        with self.assertRaises(NumericalDegeneracyError):
            solve([(1, 0, 0), (1, 1e-30, 1)], (0, 0), (1, 0))

    def test_near_shared_road_is_not_false_connection(self):
        with self.assertRaises(NumericalDegeneracyError):
            solve([(0, 1, 0), (0, 1, 1e-30)], (0, 0), (1, 1e-30))

    def test_cli_example(self):
        result = subprocess.run([sys.executable, "-m", "shortestpath", "--input",
                                 str(ROOT / "examples" / "arrangement.json")],
                                text=True, capture_output=True, check=True)
        answer = json.loads(result.stdout)
        self.assertFalse(answer["certified"])
        self.assertTrue(math.isfinite(answer["distance"]))


if __name__ == "__main__":
    unittest.main()
