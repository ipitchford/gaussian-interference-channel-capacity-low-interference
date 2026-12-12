# Capacity of real Gaussian interference channels at low interference, an exact Z-channel corner slope, and a high-power symmetric sum capacity

Author: Anonymous. Date: 12 December 2026. Text CC0-1.0; code MIT (see LICENSE, LICENSE-MIT).

Version 0.1.0-candidate. DOI [10.5281/zenodo.25135672](https://doi.org/10.5281/zenodo.25135672) (all versions: [10.5281/zenodo.25135671](https://doi.org/10.5281/zenodo.25135671)). Repository https://github.com/ipitchford/gaussian-interference-channel-capacity-low-interference. Page https://evidencepress.org/releases/gaussian-interference-channel-capacity-low-interference/

## What this is

Two transmitter-receiver pairs sharing a band form an interference channel. For the real Gaussian two-user channel with weak cross-links, the capacity region has been open for decades outside special regimes. The paper `manuscript.pdf` proves:

1. **Theorem 1.** The whole capacity region on six explicit domains with low received interference (from at most 1/20 of the noise at direct powers of at least 3+10c, up to 1/5 at direct powers of at least 150). The boundary is formed by two Gaussian superposition curves.
2. **Theorem 2 and Corollary 3.** The Gaussian Z-channel capacity region on an explicit set, which allows large received interference when the interfered user is strong enough (a restricted case of Conjecture 1 of Nair and Zhao, ISIT 2026), and the exact slope of the boundary at Costa's corner point for every interferer power when p >= max{1/(1-a), 1+sqrt(1-a)+1/sqrt(1-a)}.
3. **Theorems 4 and 5.** For the symmetric channel with cross gain g <= 1/23, a sum-rate upper bound valid at every power, attained exactly for P >= P0 = (1-g^3)/(g^3(1+g)), with a necessary power bound that matches P0 to leading order as g -> 0.
4. **Corollary 6 (new in this release).** The sum bound for unequal powers, within an explicit gap.

All are sufficient conditions on explicit parameter sets. The general weak-interference region remains open.

## Status

AI-assisted. Proofs re-derived internally; finite certificates recomputed independently in exact arithmetic; numerical counterexample searches negative. Not peer reviewed. The analytic proofs are not formalised in a proof assistant.

## Contents

- `manuscript.tex`, `manuscript.pdf`, `fig_regions.pdf`, `fig_threshold.pdf`: the paper and its figures.
- `code/gic_checks.py`: independent exact checks (rational arithmetic and sympy) of the hypotheses of Proposition 8 over the six rows of Theorem 1, the uniform row tests, the elimination (28), the six-step certificate of Theorem 10, the identities of Theorems 4-5 and Corollary 6, and every worked number. Log: `logs/gic_checks.log`.
- `code/original/`: rational certificates written while the paper was developed (`constants.py`, `high_certificate.py`, `threshold.py`, `benchmarks.py`, `region.py`, `support.py`, `segment.py`) and 70-digit decimal transcription checks (`audit_grid.py`, `audit_region.py`). Outputs: `data/*.csv`, `logs/*.log`. The table `data/region.csv` written by `region.py` (19 MB) is shipped in two pieces to respect a per-file size limit; rebuild it byte for byte with `{ cat data/region-part1.csv; tail -n +2 data/region-part2.csv; } > data/region.csv` (SHA-256 c6d2473b224d2e21add8412cdaebe2cf9e9ee7b5ab1d57d27c147abf5454a361) before running `audit_region.py` on the shipped data alone; `replay.sh` regenerates it directly.
- `code/figures.py`: draws the figures into `figures/`.
- `code/replay.sh`: runs everything.

## Replay

From the package root, with uv installed:

```sh
PY="uv run --no-project --python 3.12 --with sympy --with mpmath --with matplotlib --with numpy python3" sh code/replay.sh
```

Measured time: about 63 s on a laptop, single thread, under 100 MB of memory. The script rewrites `data/`, `logs/` and `figures/`; run it on a copy to keep the shipped receipts. Version lines in logs may differ between interpreters. The certificates in `code/original/` need only the Python standard library; `gic_checks.py` needs sympy and mpmath; `figures.py` needs numpy and matplotlib.

To rebuild the PDF: `latexmk -pdf manuscript.tex` (needs the two figure PDFs beside it).

`SHA256SUMS` lists the hash of every file.
