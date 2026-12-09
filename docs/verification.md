# Verification and reproducibility

Run `make check` after installing the package. For standard-library-only exact work, run `python3 scripts/verify.py --exact-only`.

The runner executes the existing independent checkers in an isolated temporary directory. New JSON results and logs are copied to `build/verification/full/` or `build/verification/quick/`. It validates completion, comparison counts, exclusions, and failures explicitly; it does not interpret a process exiting successfully as proof that its recorded outcome passed. Do not use Python `-O` or `PYTHONOPTIMIZE`.

## Evidence layers

| Layer | Implementation | What it checks | What it does not establish |
| --- | --- | --- | --- |
| Exact generic audit | `research/verification_independent_exact.py` | Sparse/full equality and path/potential certificates on rational-normal cases | Universal hull theorem, asymptotic complexity, arbitrary radical sums |
| Symbolic limits | `research/verification_symbolic_limits.py` | Polynomial-sign perturbations, genericity, limiting topology and original distances | Ordered independent infinitesimals or the fast deterministic implementation |
| Numerical sparse solver | `src/shortestpath/sparse.py` | Actual sparse graph construction on accepted float64 inputs | Certified distances or complete degeneracy detection |
| Numerical corpus comparison | `research/verification_compare_fast.py` | Distance, path endpoints, road incidence, length, and rejection counts | An exact certificate for accepted numerical answers |
| Proof reviews | `research/referee_*_20261009.txt` | Scoped mathematical and literature objections | Independent human review or formal proof |

The committed generic corpus has 700 cases in seven families and seed 2026100914. Its largest input has 17 roads. The symbolic corpus has 38 comparisons: 36 symbolic-limit graphs and two elementary cases. The audits deliberately use slow enumeration and rational unit normals, which make final distances rational.

The numerical snapshot accepted 442 cases and rejected 258. Its maximum recorded relative discrepancy was about 6.97e-10; agreement is tested at tolerance 1e-8. Counts can depend on numerical dependencies and future fixes. Rejections remain in the denominator and are not successes. Initial false-disconnection failures are preserved in `research/verification_fast_initial_failures.json`.

## Additional investigation checks

From the repository root:

```sh
python3 research/referee_secant_check.py
python3 research/referee_geometry_independent_check_20261009.py
python3 research/first_secant_shortcut_exact.py 1500
python3 research/secant_length_inequality_exact.py 1000
python3 research/hull_graph_exact_audit.py 500
```

These legacy commands may write results directly under `research/`; use a disposable checkout when preserving the recorded files matters. Some older generators have bounded searches or excluded cases, documented in their reports. They are not included automatically in the primary runner.

## Meaningful next steps

- Human expert review of the record dichotomy, first-secant lemma, hull preservation, and limit argument.
- A certified implementation of the exact deterministic topology construction.
- Formalization of the geometric lemmas and continuity argument.

Finite passing tests are evidence against particular implementation errors and counterexample families, not a theorem certificate.
