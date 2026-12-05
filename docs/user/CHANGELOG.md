# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-04

### Added

- End-to-end CLI: `build-db`, `probe`, `mine`, `assemble`, `search`, `evidence`,
  `score`, `report`, `status`, plus the `run`/`pipeline` convenience entry points.
- Deterministic synthetic smoke data generator (`scripts/make_smoke_data.py`).
- Asset acquisition tooling (`scripts/build_assets.py`) with URL fetch, SHA256
  verification, skip/force behavior, normalization, and manifest generation.
- Manual asset acquisition guide (`docs/ASSET_ACQUISITION.md`) covering CARD,
  BacMet2, TnCentral/ISfinder, Pfam, and NCBI taxonomy sources.
- Packaging metadata (`MANIFEST.in`, sdist/wheel), `LICENSE`,
  `THIRD_PARTY_LICENSES.md`, `CITATION.cff`, and release notes.
- Reproducible container image based on micromamba with pinned BLAST+ 2.12 and
  HMMER 3.4 from `environment.yml`.
- GitHub Actions CI for tests, lint, coverage, package build, real BLAST/HMMER
  smoke, and Docker image verification.

### Changed

- Removed unused imports, dead code, unused constants, and the no-op
  `--max-radius` CLI option.
- Removed UTF-8 BOMs from Python sources and normalized import ordering.
- CLI defaults now reference shared pipeline constants instead of hard-coded
  values.

### Verified

- `python -m pytest -q`: 385 passed.
- `pytest --cov=extarg`: 90% total coverage.
- `ruff check extarg tests scripts`: clean.
- Real BLAST+ and HMMER smoke paths exercised locally (WSL) and wired into CI.

### Release boundaries

- No third-party raw assets or derived panels are attached to releases. Use
  `scripts/build_assets.py` and `docs/ASSET_ACQUISITION.md` to obtain them.
- CARD and BacMet2 are non-commercial/redistribution-unconfirmed; ISfinder
  prohibits redistribution. Derived panels containing those sources must not be
  redistributed.
- No truth set or calibrated sensitivity/specificity validation is included in
  this release.
