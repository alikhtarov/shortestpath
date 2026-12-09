# Shortest paths on line arrangements

A research project on exact Euclidean shortest paths constrained to the union of **N infinite lines**. Given two points S and T on those lines, find the shortest route along the lines and its length.

The [working manuscript](paper/line_arrangement_hull_proof.pdf) proposes an **O(N log N)-time, O(N)-space algorithm** in an exact-real model. Its central claim is that the edges of one 3D convex hull select a linear number of line-switching locations that preserve an optimum.

**Status: proposed result under review.** The proof has undergone scoped AI reviews and finite computational checks, but not independent human expert review or formal verification. Novelty remains provisional. The runnable solver here is an **uncertified float64/SciPy prototype**, not an implementation of the exact deterministic algorithm or its general symbolic perturbation scheme.

## Start here

| Material | Link |
| --- | --- |
| Revised manuscript, including predicate contract | [PDF](paper/line_arrangement_hull_proof.pdf) · [LaTeX](paper/line_arrangement_hull_proof.tex) |
| Verification findings and limitations | [PDF](paper/line_arrangement_verification_report.pdf) · [LaTeX](paper/line_arrangement_verification_report.tex) |
| How the construction works | [Algorithm guide](docs/algorithm.md) |
| Reproduction commands and evidence scope | [Verification guide](docs/verification.md) |
| Prior work and unresolved literature questions | [Literature audit](research/referee_literature_20261009.txt) |

## Quick start

Python 3.11 or newer:

```sh
git clone https://github.com/alikhtarov/shortestpath.git
cd shortestpath
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e .
shortestpath --input examples/arrangement.json
```

The example contains 16 lines with S = (0, 0) and T = (1, 0). A smaller example, `examples/two-roads.json`, has exact distance 5/4.

```python
from shortestpath import solve, NumericalDegeneracyError

try:
    result = solve([(3, -4, 0), (3, 4, 3)], (0, 0), (1, 0))
    print(result["distance"])       # approximately 1.25
    print(result["path"])
    print(result["certified"])      # False
except NumericalDegeneracyError as error:
    print("Numerical prototype declined the input:", error)
```

Each line is `(a, b, c)` for **a*x + b*y = c**. Terminals are coordinate pairs on the input union. JSON inputs use `lines`, `S`, and `T`, with ordinary numeric coordinates. Returned `path_roads` index the original input lines; `path` includes traversed graph vertices, including collinear points.

Ill-conditioned or detected nongeneric inputs raise `NumericalDegeneracyError`. Rejection is not a declaration that the mathematical problem has no path. Accepted results remain uncertified; the prototype does not detect every possible numerical degeneracy.

## Run the checks

```sh
make test          # API/CLI smoke tests and numerical bug regressions
make verify        # 700 exact generic cases, 38 degeneracy cases, numerical comparison
make verify-quick  # smaller development run
make scaling       # sparse graph sizes and explicit operation counters
```

The exact audits need only the Python standard library:

```sh
python3 scripts/verify.py --exact-only
```

The runner writes fresh results and logs under `build/verification/`, leaving the committed evidence unchanged. It checks machine-readable outcomes and exits nonzero on failure. Assertions must remain enabled.

The October 9, 2026 investigation recorded:

- 700/700 exact sparse/full distance comparisons, with no exclusions and full-graph path/potential certificates.
- 38/38 degenerate or elementary comparisons, including 36 symbolic-limit graphs.
- 1,400 direct rational first-secant checks, plus separate geometry searches.
- Numerical comparison: 442 accepted cases passed within tolerance; 258 were rejected. A false-disconnection bug on near-parallel inputs was found and fixed; the initial failures are retained.

These counts support reproducibility and falsification. They do not prove the universal theorem or its asymptotic bound. See the [verification guide](docs/verification.md) for independence and arithmetic limitations.

## Build the paper

The checked-in PDFs are the reviewed working snapshots. To rebuild locally, install a TeX distribution with `pdflatex`, the AMS packages, Latin Modern, `microtype`, `hyperref`, `fancyhdr`, `enumitem`, and `longtable`, then run:

```sh
make paper
```

Rebuilt PDFs go to `build/paper/`. The canonical source and predicate appendix are in `paper/`; compatibility entry points remain in `research/` so older commands still work. No compilation step silently replaces the recorded PDFs.

## Repository layout

| Directory | Purpose |
| --- | --- |
| `paper/` | Manuscript and verification report, PDF and LaTeX |
| `src/shortestpath/` | Packaged numerical sparse prototype |
| `examples/` | Ready-to-run arrangements |
| `tests/` | Package behavior and bug-regression tests |
| `scripts/` | Isolated verification runner |
| `research/` | Exact checkers, recorded verification data, and scoped AI reviews |
| `docs/` | Algorithm, verification, and provenance |

`make verify` runs the three `research/verification_*` suites. The other checkers in `research/` are run by hand; see the [verification guide](docs/verification.md).

## Contributing

Counterexamples and proof objections are particularly useful. Include the manuscript version or commit, exact line equations and terminals where possible, and an unrestricted comparison path. See [CONTRIBUTING.md](CONTRIBUTING.md).

The investigation and code were developed with AI assistance. Reports named `referee_*` describe separate AI tasks from the same model family; they are not human peer reviews. See [provenance](docs/provenance.md).

## License

Code, scripts, tests, examples, and data files are under the [MIT License](LICENSE). The manuscript, verification report, documentation, and written reports are under [CC BY 4.0](LICENSE-docs).
