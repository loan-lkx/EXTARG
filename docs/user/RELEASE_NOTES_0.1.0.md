# EXTARG 0.1.0 release notes

Release date: 2026-12-04

## Highlights

- Complete CLI workflow from reference database construction to attribution
  reports (`build-db` → `probe` → `mine` → `assemble` → `search` →
  `evidence` → `score` → `report`).
- Deterministic synthetic smoke data for tool wiring and format checks.
- Reproducible container image with pinned BLAST+ 2.12 and HMMER 3.4.
- Asset acquisition tooling with SHA256 verification and a manual-source guide.

## Install

From wheel/sdist:

```bash
python -m pip install extarg-0.1.0-py3-none-any.whl
```

From source:

```bash
python -m pip install .
```

Conda environment:

```bash
conda env create -f environment.yml
```

Container:

```bash
docker build -t extarg .
docker run --rm extarg --help
```

## Assets

`assets/` is not distributed. Follow [`ASSET_ACQUISITION.md`](ASSET_ACQUISITION.md):

```bash
python scripts/build_assets.py fetch --config assets/sources.json
# place manual sources listed by the command, then:
python scripts/build_assets.py normalize --config assets/sources.json
python scripts/build_assets.py validate --config assets/sources.json
```

`fetch` exits with code 2 while manual sources remain; this is expected.

## Quality gates

- Tests: 385 passed (`python -m pytest -q`).
- Coverage: 90% total (`pytest --cov=extarg`).
- Lint: `ruff check extarg tests scripts` clean.
- CI: tests on Ubuntu/Windows and Python 3.10–3.12, lint, coverage, package
  build, real BLAST/HMMER smoke, Docker image build and in-container smoke.

## Release assets

Attach only:

- `extarg-0.1.0-py3-none-any.whl`
- `extarg-0.1.0.tar.gz`

Do **not** attach `assets/`, derived panels, or any CARD/BacMet2/ISfinder data.
Synthetic smoke data can be regenerated with `scripts/make_smoke_data.py`.

## Known limitations

- No real-sample truth set or calibrated sensitivity/specificity validation yet.
- CARD is limited to non-commercial research use; commercial use requires
  permission.
- BacMet2 redistribution terms are unconfirmed.
- ISfinder is non-commercial and prohibits redistribution; panels containing it
  must not be redistributed.

## Citation

See [`CITATION.cff`](../../CITATION.cff).
