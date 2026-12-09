#!/usr/bin/env python3
"""Reproduce audits in an isolated working directory, preserving recorded data."""
from __future__ import annotations

import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="70 generic cases and base degeneracies")
    parser.add_argument("--exact-only", action="store_true", help="Skip the NumPy/SciPy prototype")
    args = parser.parse_args()
    require(__debug__ and not os.environ.get("PYTHONOPTIMIZE"),
            "Assertions must be enabled; remove PYTHONOPTIMIZE and Python -O.")
    count = 70 if args.quick else 700
    out = ROOT / "build" / "verification" / ("quick" if args.quick else "full")
    out.mkdir(parents=True, exist_ok=True)
    summary = {"mode": "quick" if args.quick else "full", "python": platform.python_version(),
               "exact_only": args.exact_only, "status": "running"}
    summary_path = out / "run-summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    with tempfile.TemporaryDirectory(prefix="shortestpath-audit-") as directory:
        work = Path(directory)
        (work / "research").mkdir()

        def run(name, arguments=()):
            print(f"Running {name} ...", flush=True)
            result = subprocess.run([sys.executable, str(ROOT / "research" / name), *arguments],
                                    cwd=work, text=True, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT)
            (out / (Path(name).stem + ".log")).write_text(result.stdout)
            for path in (work / "research").glob("*.json"):
                shutil.copy2(path, out / path.name)
            if result.returncode:
                print(result.stdout, file=sys.stderr)
                raise RuntimeError(f"{name} exited with {result.returncode}")

        def read(name):
            return json.loads((work / "research" / name).read_text())

        run("verification_independent_exact.py", [str(count)])
        generic = read("verification_independent_exact_results.json")
        require(generic["counterexample"] is None and generic["comparisons"] == count
                and not generic["excluded"], "Exact corpus failed or excluded a case")
        summary["exact_generic_comparisons"] = generic["comparisons"]
        run("verification_symbolic_limits.py", ["--base-only"] if args.quick else [])
        symbolic = read("verification_symbolic_limits_results.json")
        require(symbolic["complete"] and symbolic["summary"]["status"] == "passed",
                "Symbolic audit is incomplete or failed")
        require(all(case["status"] == "passed" for case in symbolic["cases"]),
                "A symbolic case failed")
        if not args.quick:
            require(symbolic["summary"]["exact_distance_comparisons"] == 38,
                    "Unexpected full degeneracy corpus size")
        summary["exact_degeneracy_comparisons"] = symbolic["summary"]["exact_distance_comparisons"]
        if not args.exact_only:
            run("verification_compare_fast.py")
            numeric = read("verification_fast_comparison_results.json")
            require(not numeric["errors"] and numeric["accepted"] > 0
                    and numeric["accepted"] + numeric["rejected"] == count,
                    "Numerical corpus contains failures or missing cases")
            summary["numerical"] = {key: numeric[key] for key in
                                    ("accepted", "rejected", "path_checks", "max_rel_error")}
            summary["dependencies"] = {name: importlib.metadata.version(name)
                                       for name in ("numpy", "scipy")}
    summary["status"] = "passed"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"Results: {out.relative_to(ROOT)}")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"VERIFICATION FAILED: {error}", file=sys.stderr)
        raise SystemExit(1)
