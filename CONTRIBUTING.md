# Contributing

Start with the working manuscript and verification report linked from the README.

For a proof objection, identify the exact lemma, assumptions, and implication in question. For a counterexample, provide line equations a*x + b*y = c, terminals S and T, and preferably exact rational coordinates. Include a shorter unrestricted path or an exact full-arrangement comparison when possible.

For numerical bugs, distinguish a rejected input from an incorrect accepted answer. Include the commit, Python/NumPy/SciPy versions, command, and complete minimal input. The prototype is explicitly uncertified.

Before submitting a code change:

```sh
python3 -m pip install -e .
make check
```

Keep the independent exact checkers geometrically independent from the numerical solver. Do not make a checker call the solver's intersection, clipping, hull, or length helpers. Preserve recorded failures and do not silently drop excluded or rejected cases from reported totals.

Write new results under `build/` unless intentionally replacing a dated evidence snapshot. Explain any changes to the manuscript's assumptions, arithmetic model, or claimed complexity. Document which files a change affects.

Changes to licensing or manuscript attribution are maintainer decisions.
