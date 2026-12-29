# LigandX v1.0.0

Single-file ligand preparation pipeline for molecular docking:
PubChem/ChemSpider/ChEMBL fetching, MMFF94s/MMFF94/UFF/GAFF/Ghemical
geometry optimization and conversion to MOL2, PDBQT, SDF, PDB and MOL.

## Install with pip

    pip install .

After installation the guided menu is available as a command:

    ligandx

and every subcommand works too (ligandx run / fetch / optimize / convert /
engines). The program stays a single file (LigandX.py) that can also be run
without installing: python LigandX.py

## Install with conda (recipe in this folder)

    conda build .            # produces a conda package
    conda install --use-local ligandx

or directly:

    conda install -c conda-forge rdkit pandas openpyxl meeko gemmi openbabel
    pip install .

## Optional engines

- Open Babel (GAFF / Ghemical force fields, extra conversions):
  conda install -c conda-forge openbabel
- meeko + gemmi (flexible PDBQT for AutoDock Vina, recommended):
  pip install meeko gemmi
