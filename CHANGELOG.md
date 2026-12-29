# Changelog

All notable changes to **LigandX** are documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [1.0.0] - 2026-12-28 — "Desmodus rotundus"

Initial public release of LigandX as a standalone, single-file Python package.

### Added

**STEP 1 — Fetch**
- Bulk download of structures and molecular properties from PubChem, ChemSpider
  and ChEMBL, or fully offline processing of local SMILES inputs.
- Automatic identifier recognition: PubChem CIDs, ChemSpider record IDs, ChEMBL
  IDs, InChIKeys, chemical names and raw SMILES strings.
- Input tables (CSV/TSV/TXT/XLSX, e.g. ADMET tables) with automatic delimiter
  detection and automatic identification of the identifier and name columns;
  directories of `.smi`/`.smiles` files; local `.sdf`/`.mol`/`.mol2` structures
  (the fetch step is skipped for those).
- 3D structures preferred with automatic 2D fallback (3D coordinates are
  generated later during optimization).
- Downloaded properties (formula, molecular weight, XLogP, TPSA, H-bond
  donor/acceptor counts, rotatable bonds, InChIKey, canonical SMILES) saved to
  `fetched_properties.csv`.
- Parallel downloads with thread-safe PubChem rate limiting (max 5
  requests/second), automatic retries with exponential backoff and per-molecule
  error reporting that never kills the batch.

**STEP 2 — Optimize**
- 3D coordinate generation with ETKDGv3 (including a random-coordinate retry)
  for 2D structures or missing coordinates.
- Geometry optimization with RDKit (MMFF94s, MMFF94, UFF) or Open Babel
  (MMFF94s, MMFF94, UFF, GAFF, Ghemical).
- Automatic force-field fallback chain MMFF94s → MMFF94 → UFF, or strict
  single-force-field mode.
- Optional multi-conformer generation with lowest-energy conformer selection
  (RDKit engine).
- Explicit hydrogen addition, reproducible random seeds, configurable iteration
  limit and parallel multi-process optimization.
- Energy, convergence, force field and engine stored as SD properties of every
  optimized ligand.

**STEP 3 — Convert**
- Conversion to MOL2 (always generated), PDBQT, SDF, PDB and MOL
  (V2000 or V3000).
- Built-in SYBYL MOL2 writer (atom typing, substructure records, Gasteiger /
  MMFF94s / zero partial charges).
- Built-in rigid PDBQT writer (AutoDock atom types, non-polar hydrogens merged
  into their parent carbons, polar hydrogens kept as HD).
- Flexible PDBQT with torsion tree via Meeko (recommended for AutoDock Vina) or
  Open Babel, with automatic fallback to the built-in writer.
- One subfolder per output format or a single flat folder; automatic repair of
  missing explicit hydrogens before writing docking files.

**CLI and reports**
- Guided interactive menu (`ligandx` or `python LigandX.py`) with step-by-step
  questions and sensible defaults.
- Subcommands: `run` (full pipeline), `fetch`, `optimize`, `convert`,
  `engines` (engine/dependency report) and `package` (self-packaging).
- Every option available as a command-line flag; `-y`/`--yes` for fully
  non-interactive runs (defaults accepted automatically).
- Per-stage CSV summary reports, a combined `summary.csv` for the full
  pipeline, and a timestamped detailed log file for every run.

**Packaging**
- Single-file program installable with pip (console entry point `ligandx`) and
  with conda (recipe included as `meta.yaml`, `noarch: python`).
- `package` subcommand that generates a pip/conda-installable folder
  (LigandX.py, pyproject.toml, meta.yaml, README.md) directly from the
  standalone file, so the tool never stops being a single file.
- Packaging metadata: pyproject.toml, conda meta.yaml, MIT LICENSE and README.
