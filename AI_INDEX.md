# AI_INDEX: Gaussian interference channel capacity results

Machine-oriented index for readers and agents. Start with [README.md](README.md), then [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex)).


## Release

- Version 0.1.0-candidate, 2026-12-12. DOI [10.5281/zenodo.25135672](https://doi.org/10.5281/zenodo.25135672) (all versions: [10.5281/zenodo.25135671](https://doi.org/10.5281/zenodo.25135671)). Repository https://github.com/ipitchford/gaussian-interference-channel-capacity-low-interference. Page https://evidencepress.org/releases/gaussian-interference-channel-capacity-low-interference/
- Citation metadata: [CITATION.cff](CITATION.cff). Prior-art, limitation and extension records: [RESEARCH_GATES.json](RESEARCH_GATES.json). Release replay: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); environment: [ENVIRONMENT.txt](ENVIRONMENT.txt); continuous integration: [.github/workflows/verify.yml](.github/workflows/verify.yml); deposit metadata: [.zenodo.json](.zenodo.json).

## Problem

Real two-user Gaussian interference channel Y1 = X1 + sqrt(a) X2 + Z1, Y2 = sqrt(b) X1 + X2 + Z2, unit noise, independent messages, block-average powers p and Q, gains a, b in [0,1) multiplying powers. Rates in bits per real use. Capacity = closure of rates with vanishing average error.

## Headline claims (all proved in the manuscript; not peer reviewed; not formalised)

| Claim | Where | Machine check |
|---|---|---|
| Theorem 1: full region on six rows of Table 1 (max(aQ,bp) <= 1/20 ... 1/5; min(p,Q) >= 3+10c ... 150) | Sections 3-5 | [code/gic_checks.py](code/gic_checks.py), [code/original/region.py](code/original/region.py), [logs/gic_checks.log](logs/gic_checks.log), [logs/region.log](logs/region.log) |
| Theorem 2: Z-channel region on test (4)/(5); Corollary 3: exact corner slope w(0) = 1+(1-a)(1+p)/(ap) for every Q when p >= max{1/(1-a), 1+sqrt(1-a)+1/sqrt(1-a)} | Section 6 | [code/gic_checks.py](code/gic_checks.py), [code/original/threshold.py](code/original/threshold.py) |
| Theorem 4: symmetric sum capacity C((1+g)P) + (1/2)log2((1+g)^2/(4g)) for 0 < g <= 1/23, P >= P0 | Section 7 | [code/original/high_certificate.py](code/original/high_certificate.py), [code/original/segment.py](code/original/segment.py), [logs/high_certificate.log](logs/high_certificate.log) |
| Theorem 5: necessary power bound; exact equality set within Gaussian Han-Kobayashi coding; g^3 P_hit -> 1 | Section 8 | symbolic identities in [code/gic_checks.py](code/gic_checks.py) |
| Corollary 6: unequal-power sum bound within (1/4)log2 of an explicit ratio | Section 7.1 | [code/gic_checks.py](code/gic_checks.py) |
| Theorems 7, 9, 10: entropy inequalities for arbitrary independent finite-second-moment vectors | Sections 4, 6, 7 | numerical searches (not shipped) found no violation |

## Not claimed

General weak-interference capacity region; full Nair-Zhao conjecture; necessity of the parameter conditions; exact attainment set between the necessary bound and P0; complex-valued channel.

## Data and receipts

- [data/](data/): exact-arithmetic sample grids (CSV).
- [logs/](logs/): outputs of every check.
- [figures/](figures/): regenerated figures.
- [SHA256SUMS](SHA256SUMS): file hashes.

## Replay

`PY="uv run --no-project --python 3.12 --with sympy --with mpmath --with matplotlib --with numpy python3" sh code/replay.sh` (about 63 s). See [code/replay.sh](code/replay.sh).

## Assurance boundary

- AI-assisted, internally checked, not peer reviewed. The analytic proofs are not formalised in a proof assistant; no Lean or other formal files are part of this release.
- Several analytic regularity steps (limits and Gaussian-smoothing arguments behind Lemmas 1-3 and Theorems 7, 9 and 10) are written in compressed form and have had internal AI-assisted checking only.
- The scripts check finite certificates, identities and worked numbers exactly; they are not a proof of the theorems. The entropy inequalities (Theorems 7, 9, 10) have numerical searches only, as evidence.
- `data/region.csv` (19 MB) ships as [data/region-part1.csv](data/region-part1.csv) and [data/region-part2.csv](data/region-part2.csv); README.md gives the rejoin command and its SHA-256.
- The paper cites public research notes in G. Mergen's *Agentic Information Theory* repository (research notes, not peer reviewed); the converses do not depend on them.
