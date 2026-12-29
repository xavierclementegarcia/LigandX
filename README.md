# LigandX v1.0.0 — *Desmodus rotundus*

![](Figures/LigandX.png)

![version](https://img.shields.io/badge/version-1.0.0-blue)
![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25738815.svg)](https://doi.org/10.5281/zenodo.25738815)
![python](https://img.shields.io/badge/python-3.8%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)


**LigandX** is a single-file Python tool that automates ligand preparation for
molecular docking. Starting from a simple table of compound identifiers (for
example an ADMET table), it downloads the structures, generates and
geometry-optimizes their 3D coordinates with standard docking force fields, and
converts them to the formats used by AutoDock Vina, AutoDock4 / AutoDock-GPU,
LeDock, PLANTS, rDock, HADDOCK and other docking programs.

The program is one file (`LigandX.py`): it can be run as-is, installed with
`pip`, installed with `conda`, or packaged for publication on PyPI — all
without ever stopping being a single file.

## What it does

| Step | What happens |
|------|--------------|
| **1 · FETCH** | Reads a table (CSV/TSV/TXT/XLSX) or a folder of `.smi`/`.smiles` files. The identifier type is recognized automatically (PubChem CID, ChemSpider record ID, ChEMBL ID, InChIKey, chemical name or raw SMILES) and structures + molecular properties are downloaded in bulk from **PubChem**, **ChemSpider** or **ChEMBL**. Local `.sdf`/`.mol`/`.mol2` structures skip this step. |
| **2 · OPTIMIZE** | Generates 3D coordinates with ETKDGv3 when the structure is 2D and geometry-optimizes every ligand with **MMFF94s / MMFF94 / UFF** (RDKit) or **GAFF / Ghemical** (Open Babel). Optional multi-conformer generation (lowest-energy conformer kept) and automatic MMFF94s → MMFF94 → UFF fallback. |
| **3 · CONVERT** | Writes docking-ready files: **MOL2** (always), **PDBQT** (Meeko / Open Babel / built-in writer), **SDF**, **PDB** and **MOL**, with Gasteiger, MMFF or no partial charges. |

Every option is asked interactively step by step (guided menu), or given
through command-line flags. Every run ends with a **CSV summary report** and a
**detailed log file**.

## Table of contents

- [Requirements](#requirements)
- [Installation](#installation)
  - [Run without installing](#run-without-installing)
  - [Install from the repository](#install-from-the-repository)
  - [Install locally from the downloaded LigandX.py](#install-locally-from-the-downloaded-ligandxpy)
  - [Install with conda](#install-with-conda)
  - [Install from PyPI](#install-from-pypi)
- [Quick start](#quick-start)
- [Usage](#usage)
- [Input formats](#input-formats)
- [Data sources](#data-sources)
- [Engines and force fields](#engines-and-force-fields)
- [Output structure](#output-structure)
- [Troubleshooting](#troubleshooting)
- [Citations](#citations)
- [Author](#author)
- [License](#license)

## Requirements

- **Python 3.8 or newer** (`python3 --version` / `py -3 --version`).
- Required Python packages: `rdkit`, `pandas`, `openpyxl`
  (`requests` is also installed by the package; without it LigandX falls back
  to the Python standard library for downloads).
- Optional engines:
  - **meeko + gemmi** — flexible PDBQT with torsion tree, recommended for
    AutoDock Vina: `pip install meeko gemmi`
  - **Open Babel** — GAFF / Ghemical force fields and extra conversion routes:
    `conda install -c conda-forge openbabel` (or `pip install openbabel-wheel`)

Check what is installed at any time with:

```bash
ligandx engines          # or: python3 LigandX.py engines
```

## Installation

| Method | How | Then run it with |
|--------|-----|------------------|
| No installation | `python3 LigandX.py` | `python3 LigandX.py <command>` |
| From this repository | `pip install .` | `ligandx` |
| From the downloaded `.py` alone | `LigandX.py package` + `pip install` | `ligandx` |
| With conda | `conda build .` + `conda install --use-local ligandx` | `ligandx` |
| From PyPI | `pip install ligandx` *(once published)* | `ligandx` |

### Run without installing

LigandX works directly as a script — nothing is copied outside the folder and
no entry point is created. You only need the dependencies in the Python that
runs it:

```bash
# 1) install the dependencies
# Linux / macOS
python3 -m pip install rdkit pandas openpyxl
# Windows
py -3 -m pip install rdkit pandas openpyxl

# 2) run the program from the folder that contains LigandX.py
# Linux / macOS
python3 LigandX.py
# Windows
py -3 LigandX.py
```

Without arguments LigandX opens the **guided menu**. Every subcommand works
too, for example:

```bash
python3 LigandX.py run -i my_ligands.csv --source pubchem -y
```

### Install from the repository

Clone (or download) this repository and install it with pip. This creates the
`ligandx` command and pulls the dependencies automatically:

```bash
git clone https://github.com/xavierclementegarcia/LigandX.git
cd LigandX

# Linux / macOS
python3 -m pip install .
# Windows
py -3 -m pip install .
```

Or install directly from GitHub without cloning:

```bash
python3 -m pip install git+https://github.com/xavierclementegarcia/LigandX.git
```

Optional extras at install time (flexible PDBQT for AutoDock Vina):

```bash
python3 -m pip install ".[pdbqt]"          # Windows: py -3 -m pip install ".[pdbqt]"
```

> **Tip:** installing inside a dedicated environment keeps things clean:
> `python3 -m venv .venv && source .venv/bin/activate`
> (Windows: `py -3 -m venv .venv` and then `.venv\Scripts\activate`).

### Install locally from the downloaded LigandX.py

If all you have is the single `LigandX.py` file (downloaded from GitHub or a
Release), pip cannot install it directly — pip needs packaging metadata
(`pyproject.toml`), and `pip install LigandX.py` fails. LigandX generates that
metadata itself with the built-in `package` command:

```bash
# Linux / macOS
python3 LigandX.py package ligandx-pkg      # creates the ./ligandx-pkg folder
python3 -m pip install ./ligandx-pkg

# Windows
py -3 LigandX.py package ligandx-pkg
py -3 -m pip install .\ligandx-pkg
```

`package` writes `LigandX.py`, `pyproject.toml`, `meta.yaml` (conda recipe) and
`README.md` into the target folder. It only needs Python — no chemistry
dependencies — and after `pip install` the `ligandx` command is available.
The original `LigandX.py` keeps working standalone as before.

Use `--name` to change the distribution name (default `ligandx`):

```bash
python3 LigandX.py package ligandx-pkg --name ligandx
```

### Install with conda

**Option A — conda environment + pip install (simplest):**

```bash
# 1) create an environment with the whole chemistry stack
conda create -n ligandx -c conda-forge python=3.12 rdkit pandas openpyxl requests meeko gemmi openbabel
conda activate ligandx

# 2) install LigandX itself, from the repository root
python -m pip install .
```

**Option B — build a conda package from the included recipe (`meta.yaml`):**

```bash
conda install -c conda-forge conda-build
conda build .                        # from the repository root
conda install --use-local ligandx
```

The conda package is `noarch: python` and declares every engine (RDKit,
Open Babel, meeko, gemmi) as a dependency, so `conda install --use-local
ligandx` brings the complete toolkit in one step.

### Install from PyPI

> **Status: pending publication.** This section is ready for the day LigandX
> is published on PyPI as `ligandx`.

Once published:

```bash
# Linux / macOS
python3 -m pip install ligandx
# Windows
py -3 -m pip install ligandx
```

With flexible-PDBQT support (meeko + gemmi):

```bash
python3 -m pip install "ligandx[pdbqt]"
```

<details>
<summary>Maintainer — publishing checklist (click to expand)</summary>

From the repository root (contains `LigandX.py`, `pyproject.toml`,
`README.md`, `LICENSE`):

```bash
python3 -m pip install --upgrade build twine
python3 -m build                   # creates dist/ligandx-1.0.0.tar.gz + .whl
python3 -m twine upload dist/*     # needs a PyPI account + API token
```

The same can be done starting from the standalone file alone:
`python3 LigandX.py package dist_pkg` and then build from `dist_pkg/`.

After publishing: enable the PyPI badges commented out at the top of this
README, and update this section (remove the *pending publication* note).

</details>

## Quick start

Open the guided menu (recommended for first use):

```bash
ligandx          # or: python3 LigandX.py   /   py -3 LigandX.py
```

The menu shows which engines are installed and asks step by step what to do:
choose the full pipeline (`run`), point it to your ligand table, pick the
database, engine, force field and output formats. Every question has a
sensible default — press Enter to accept it.

Full pipeline in one command (non-interactive, defaults everywhere):

```bash
ligandx run -i admet_table.csv --source pubchem --id-column CID -o results -y
```

Or run the three stages separately:

```bash
ligandx fetch    -i admet_table.csv --source pubchem --id-column CID -o results
ligandx optimize -i results/1_fetched --engine rdkit --force-field mmff94s --conformers 5
ligandx convert  -i results/2_optimized --formats mol2,pdbqt,pdb,sdf --charges gasteiger
```

(`ligandx` can be replaced by `python3 LigandX.py` or `py -3 LigandX.py` when
running without installing.)

Then dock with AutoDock Vina:

```bash
vina --receptor protein.pdbqt --ligand results/3_docking/pdbqt/aspirin.pdbqt --out out.pdbqt
```

## Usage

Any option that is not given as a flag is asked interactively; with `-y/--yes`
the defaults are accepted instead (fully non-interactive, ideal for scripts
and CI). `--version` prints the version.

| Command | Description |
|---------|-------------|
| `run` | Full pipeline: fetch → optimize → convert |
| `fetch` | Download structures + properties only |
| `optimize` | Generate 3D coordinates and optimize |
| `convert` | Convert optimized SDF files to docking formats |
| `engines` | Show installed engines, versions and force fields |
| `package` | Build a pip/conda-installable package from this file |
| *(no command)* | Open the guided menu (needs an interactive terminal) |

### fetch

```bash
ligandx fetch -i <table_or_dir> [options]
```

| Option | Description |
|--------|-------------|
| `-i, --input PATH` | Table file (CSV/TSV/TXT/XLSX) or directory with `.smi` files, structures or tables |
| `-s, --source NAME` | `pubchem` \| `chemspider` \| `chembl` \| `smiles` (local, no network) |
| `-c, --id-column NAME` | Table column with the ligand identifiers (auto-detected if omitted) |
| `-n, --name-column NAME` | Optional column with ligand names (used for file names) |
| `-o, --out-dir PATH` | Project base folder (default `./ligandx_output`) |
| `--fetch-folder NAME` | Folder for downloaded structures (default `1_fetched`) |
| `-d, --dimension` | `auto` (default) \| `3d` \| `2d` — dimension requested from the database |
| `-w, --workers N` | Parallel download workers (default 4) |
| `--chemspider-key KEY` | RSC ChemSpider API key (or set `CHEMSPIDER_API_KEY`) |
| `-y, --yes` | Accept defaults without asking |

### optimize

```bash
ligandx optimize -i <folder> [options]
```

| Option | Description |
|--------|-------------|
| `-i, --input DIR` | Folder with structures (`.sdf` `.sd` `.mol` `.mol2` `.smi`) |
| `-e, --engine` | `rdkit` (default) \| `openbabel` |
| `-f, --force-field` | `mmff94s` (default) \| `mmff94` \| `uff` \| `gaff` \| `ghemical` (GAFF/Ghemical need Open Babel) |
| `--strategy` | `auto` (default) — fall back MMFF94s → MMFF94 → UFF; `strict` — selected force field only |
| `--conformers N` | ETKDGv3 conformers per ligand; the lowest-energy one is kept (default 1, RDKit only) |
| `--max-iters N` | Maximum optimization iterations (default 500) |
| `--no-hydrogens` | Do not add explicit hydrogens before optimizing |
| `--reembed` | Regenerate 3D coordinates even if the input is already 3D |
| `--seed N` | Random seed for ETKDG (default 42) |
| `-o, --out-dir PATH` | Project base folder (default `./ligandx_output`) |
| `--folder NAME` | Folder for optimized structures (default `2_optimized`) |
| `-w, --workers N` | Parallel processes (default: CPU count, max 8) |
| `-y, --yes` | Accept defaults without asking |

### convert

```bash
ligandx convert -i <folder> [options]
```

| Option | Description |
|--------|-------------|
| `-i, --input DIR` | Folder with the optimized `.sdf` structures |
| `-f, --formats LIST` | Comma-separated: `mol2,pdbqt,sdf,pdb,mol` (default: all five; MOL2 is always included) |
| `-e, --engine` | `rdkit` (default, built-in writers) \| `openbabel` |
| `--pdbqt-backend` | `auto` (default) \| `meeko` (flexible, recommended) \| `openbabel` \| `builtin` (rigid) |
| `--charges` | Partial charges for MOL2: `gasteiger` (default) \| `mmff` \| `none` |
| `--flat` | Write all formats into one folder instead of one subfolder per format |
| `--v3000` | Force V3000 for SDF/MOL output |
| `--overwrite` | Regenerate files that already exist |
| `-o, --out-dir PATH` | Project base folder (default `./ligandx_output`) |
| `--folder NAME` | Folder for docking files (default `3_docking`) |
| `-w, --workers N` | Parallel processes (default: CPU count, max 8) |
| `-y, --yes` | Accept defaults without asking |

### run

Accepts every option of `fetch`, `optimize` and `convert` in one call
(`--force-field` and `--formats` are written in long form here), plus
`--fetch-folder`, `--optimized-folder` and `--formats-folder`:

```bash
ligandx run -i admet_table.csv --source pubchem --id-column CID -o results \
    --engine rdkit --force-field mmff94s --conformers 5 \
    --formats mol2,pdbqt,sdf --charges gasteiger -y
```

### package

```bash
ligandx package [DIR] [--name NAME] [-y]
```

Writes `LigandX.py` + `pyproject.toml` + `meta.yaml` + `README.md` into `DIR`
(default `ligandx_package`), ready for `pip install DIR` or `conda build DIR`.
See [Install locally from the downloaded LigandX.py](#install-locally-from-the-downloaded-ligandxpy).

### Environment variables

| Variable | Purpose |
|----------|---------|
| `CHEMSPIDER_API_KEY` | Default RSC ChemSpider API key (avoids `--chemspider-key`) |
| `LIGANDX_DEBUG=1` | Show full tracebacks when reporting a bug |

## Input formats

| Input | Example | Notes |
|-------|---------|-------|
| Table (CSV/TSV/TXT/XLSX) | an ADMET table with a `CID` column | Delimiter auto-detected; the identifier column is auto-detected and its content classified (PubChem CIDs, ChemSpider IDs, ChEMBL IDs, InChIKeys, names or SMILES) |
| `.smi` / `.smiles` files | one `SMILES name` per line | Name is optional; several files can be processed at once |
| Local structures | folder with `.sdf` / `.mol` / `.mol2` | Fetch is skipped; the pipeline starts at *optimize* |

Example table:

```text
name,CID
aspirin,2244
ibuprofen,3672
caffeine,2519
```

## Data sources

| Source | Identifiers accepted | API key | Notes |
|--------|----------------------|---------|-------|
| PubChem (NCBI) | CID, name, SMILES, InChIKey | none | 3D record preferred, 2D fallback |
| ChEMBL (EMBL-EBI) | `CHEMBL…` IDs, preferred names | none | 2D molfiles; 3D is generated during optimization |
| ChemSpider (RSC) | record ID, name, SMILES | RSC API key required | Pass `--chemspider-key` or set `CHEMSPIDER_API_KEY` |
| Local SMILES | SMILES strings | none | Fully offline; structures built from the SMILES themselves |

Downloads are throttled to PubChem's limit (5 requests/second), parallelized
and retried automatically on server errors.

## Engines and force fields

| Engine | Role | Force fields | Install |
|--------|------|--------------|---------|
| RDKit *(required)* | ETKDGv3 3D generation, optimization, built-in MOL2/PDBQT/SDF/PDB/MOL writers | MMFF94s, MMFF94, UFF | `pip install rdkit` |
| Open Babel *(optional)* | Alternative optimizer and converter | MMFF94s, MMFF94, UFF, GAFF, Ghemical | `conda install -c conda-forge openbabel` |
| meeko + gemmi *(optional)* | Flexible PDBQT with torsion tree | — | `pip install meeko gemmi` |

PDBQT backends, in order of preference: **meeko** (flexible, recommended for
AutoDock Vina) → **Open Babel** (flexible) → **built-in writer** (rigid body,
always available, merges non-polar hydrogens and keeps polar ones as HD).

## Output structure

A run with default settings produces:

```text
results/
├── 1_fetched/            # downloaded structures (.sdf / .mol / .smi)
├── 2_optimized/          # optimized 3D structures (.sdf, energy as SD property)
├── 3_docking/            # docking-ready files, one subfolder per format
│   ├── mol2/
│   ├── pdbqt/
│   ├── sdf/
│   ├── pdb/
│   └── mol/
├── fetched_properties.csv   # properties downloaded for every ligand
├── summary_fetch.csv        # per-stage reports (also summary_optimize.csv,
│                            #  summary_convert.csv)
├── summary.csv              # combined report for the full pipeline (run)
└── ligandx_20261230_104500.log   # detailed timestamped log
```

## Troubleshooting

| Symptom | Fix |
|---------|-----|
| `RDKit is required for this step` | `pip install rdkit` (or `conda install -c conda-forge rdkit`) |
| Reading an `.xlsx` table fails | `pip install openpyxl` |
| PDBQT files are rigid / "install meeko" remark | `pip install meeko gemmi` for flexible ligands with torsion tree |
| GAFF / Ghemical rejected | Those force fields need the Open Babel engine: install Open Babel and pass `--engine openbabel` |
| ChemSpider returns 401/403 | Check your RSC API key (`--chemspider-key` or `CHEMSPIDER_API_KEY`) |
| `no 3D record in PubChem` note | Not an error: the 2D structure is downloaded and 3D coordinates are generated during optimization |
| Questions cannot be asked (no terminal, CI) | Provide the flags and add `-y`; or run the guided menu in a real terminal |

## Citations

If you use these programs in your work, please cite the original papers:

**AutoDock Vina:**

> O. Trott, A. J. Olson, "AutoDock Vina: improving the speed and accuracy of
> docking with a new scoring function, efficient optimization and
> multithreading", *Journal of Computational Chemistry* 31 (2010) 455-461.
> DOI: [10.1002/jcc.21334](https://doi.org/10.1002/jcc.21334)

> J. Eberhardt, D. Santos-Martins, A. F. Tillack, S. Forli, "AutoDock Vina
> 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings",
> *J. Chem. Inf. Model.* 61 (2021) 3891-3898.
> DOI: [10.1021/acs.jcim.1c00203](https://doi.org/10.1021/acs.jcim.1c00203)

**AutoDock-GPU:**

> D. Santos-Martins, L. Solis-Vasquez, A. F. Tillack, M. F. Sanner, A. Koch,
> S. Forli, "Accelerating AutoDock4 with GPUs and Gradient-Based Local
> Search", *J. Chem. Theory Comput.* 17 (2021) 1060-1073.
> DOI: [10.1021/acs.jctc.0c01006](https://doi.org/10.1021/acs.jctc.0c01006)

**AutoDock4 (scoring used by AutoDock-GPU, and AutoGrid):**

> G. M. Morris, R. Huey, W. Lindstrom, M. F. Sanner, R. K. Belew,
> D. S. Goodsell, A. J. Olson, "AutoDock4 and AutoDockTools4: Automated
> docking with selective receptor flexibility", *Journal of Computational
> Chemistry* 30 (2009) 2785-2791. DOI: [10.1002/jcc.21256](https://doi.org/10.1002/jcc.21256)

**Virtual screening good practices:**

> M. M. Jaghoori, B. Bleijlevens, S. D. Olabarriaga, "1001 Ways to run
> AutoDock Vina for virtual screening", *J. Comput.-Aided Mol. Des.* 30
> (2016) 237-249. DOI: [10.1007/s10822-016-9900-9](https://doi.org/10.1007/s10822-016-9900-9)

## Author

**Xavier Clemente García Cevallos**
B.S. Biology student, University of Cauca (Popayán, Colombia)
Coordinator, Development Biology & Neural Plasticity Research Seedbed

- Website: <https://xavierclementegarcia.github.io/>
- GitHub: <https://github.com/xavierclementegarcia>
- LinkedIn, ORCID and CVLAC profiles are linked from the website.

## License

Released under the [MIT License](LICENSE).
