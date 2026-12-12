# Replay receipt (release 0.1.0-candidate)

The approved package was zipped, extracted into a fresh directory and replayed there once, from
2026-12-12T20:15:51Z to 2026-12-12T20:17:54Z, with one thread for numerical libraries
(`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` set to 1) on an Apple-silicon computer
running macOS. `shasum -a 256 -c SHA256SUMS` passed before the run.

| Step | Result | Wall time |
|---|---|---|
| `PY="uv run --no-project --python 3.12 --with sympy --with mpmath --with matplotlib --with numpy python3" sh code/replay.sh` on a copy (as in README.md; uv 0.10.4 resolving CPython 3.12.11, sympy 1.14.0, mpmath 1.3.0, matplotlib 3.11.2, numpy 2.5.5) | exit 0, "PASS. Deterministic checks completed."; every regenerated file in `data/`, `logs/` and `figures/` byte-identical to the shipped copy; the regenerated `data/region.csv` has SHA-256 c6d2473b224d2e21add8412cdaebe2cf9e9ee7b5ab1d57d27c147abf5454a361 and equals the rejoined parts | 77 s |
| `code/gic_checks.py` with `python -I -O` (assertions disabled; the script decides by its own failure list) | exit 0, "ALL CHECKS PASSED"; output identical to `logs/gic_checks.log` apart from the interpreter line | 42 s |
| `code/original/constants.py` and `high_certificate.py` with `python -O` | both refuse to run (exit 1: "Assertions required"; "Use Python without -O for the certificate checks.") | under 1 s |
| `latexmk -pdf -halt-on-error manuscript.tex` on a separate copy | exit 0; 26 pages; text identical to the shipped PDF | 4 s |

Peak memory of the replay was about 107 MB. The replay copy aside, the extracted package was left byte-identical.

Negative controls, each on a separate extraction of the same package:

- With the last row of Theorem 1 claimed at received interference 1/4 instead of 1/5 in `code/gic_checks.py`
  (`(F(150), F(1, 5), ...)` became `(F(150), F(1, 4), ...)`), the checker reported failures and exited 1, also under `python -O`.
- With one entry of the six-step table for g = 1/23 changed in `code/original/high_certificate.py` (4505 became 4600),
  the certificate stopped with an assertion error and exited 1.

After the replay only the version and DOI on the title page of the paper (author line), the rebuilt PDF, one paragraph of
README.md, AI_INDEX.md (extended), SHA256SUMS and these release records changed. No script, data file, log or figure changed.
Timing lines are never compared; the lines naming the Python version are excluded from log comparisons.

GitHub CI (Linux) runs on every push: the digests, `code/replay.sh` with pinned package versions, an exact comparison of the
regenerated `data/` and `logs/` with the committed files (Python version lines excluded), the hash of the regenerated
`data/region.csv`, `gic_checks.py` under `python -O`, and the refusal of the two assert-based certificates under `python -O`,
as described in ENVIRONMENT.txt.
