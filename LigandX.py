#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LigandX - automated ligand preparation pipeline for molecular docking.

A single-file command line tool that automates the complete process of ligand
optimization and format conversion for molecular docking workflows. Started
without arguments it opens a guided menu that leads step by step through the
whole preparation; every option can also be given through command line flags.


If you use these programs in your work, please cite the original papers:

  AutoDock Vina:
    O. Trott, A. J. Olson,
    "AutoDock Vina: improving the speed and accuracy of docking with a new
    scoring function, efficient optimization and multithreading",
    Journal of Computational Chemistry 31 (2010) 455-461.
    DOI: 10.1002/jcc.21334

    J. Eberhardt, D. Santos-Martins, A. F. Tillack, S. Forli,
    "AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and
    Python Bindings", J. Chem. Inf. Model. 61 (2021) 3891-3898.
    DOI: 10.1021/acs.jcim.1c00203

  AutoDock-GPU:
    D. Santos-Martins, L. Solis-Vasquez, A. F. Tillack, M. F. Sanner,
    A. Koch, S. Forli, "Accelerating AutoDock4 with GPUs and Gradient-Based
    Local Search", J. Chem. Theory Comput. 17 (2021) 1060-1073.
    DOI: 10.1021/acs.jctc.0c01006

  AutoDock4 (scoring used by AutoDock-GPU, and AutoGrid):
    G. M. Morris, R. Huey, W. Lindstrom, M. F. Sanner, R. K. Belew,
    D. S. Goodsell, A. J. Olson, "AutoDock4 and AutoDockTools4: Automated
    docking with selective receptor flexibility", Journal of Computational
    Chemistry 30 (2009) 2785-2791. DOI: 10.1002/jcc.21256

  Virtual screening good practices:
    M. M. Jaghoori, B. Bleijlevens, S. D. Olabarriaga,
    "1001 Ways to run AutoDock Vina for virtual screening",
    J. Comput.-Aided Mol. Des. 30 (2016) 237-249.
    DOI: 10.1007/s10822-016-9900-9

Author and maintainer:
    Xavier Clemente García Cevallos
    B.S. Biology student, University of Cauca (Popayán, Colombia)
    Coordinator, Development Biology & Neural Plasticity Research Seedbed
    Website: https://xavierclementegarcia.github.io/
    GitHub:  https://github.com/xavierclementegarcia
    (LinkedIn, ORCID and CVLAC profiles are linked from the website)


  STEP 1 - FETCH
      Reads a directory of SMILES files or an arbitrary table (CSV/TSV/TXT/XLSX,
      e.g. an ADMET table) that contains a column with ligand identifiers.
      The identifier type is automatically recognized (PubChem CID, ChemSpider
      record ID, ChEMBL ID, InChIKey, chemical name or raw SMILES) and the user
      is asked which remote database the identifiers belong to. Structures
      (SDF/MOL files) and molecular properties are then downloaded in bulk
      from PubChem, ChemSpider or ChEMBL.

  STEP 2 - OPTIMIZE
      Generates 3D coordinates (ETKDGv3) when the downloaded structure is 2D
      and geometry-optimizes every ligand with a standard docking force field
      chosen by the user: MMFF94s, MMFF94, UFF (RDKit and/or Open Babel) or
      GAFF / Ghemical (Open Babel). Optional multi-conformer generation
      (lowest-energy conformer is kept) and automatic MMFF94s -> MMFF94 -> UFF
      fallback are supported.

  STEP 3 - CONVERT
      Converts every optimized ligand to the docking formats selected by the
      user. MOL2 is always offered (built-in SYBYL writer, or Open Babel),
      plus PDBQT (Meeko / Open Babel / built-in writer), SDF, PDB and MOL.

The user is always asked for the names and locations of the output folders,
the CLI always reports what it is doing, and every run ends with a summary
CSV report plus a detailed log file.

Usage:
    python LigandX.py                       # guided menu (recommended)
    python LigandX.py run      -i <table_or_directory>     # full pipeline
    python LigandX.py fetch    -i <table_or_directory> [--source ...]
    python LigandX.py optimize -i <fetched_structures_dir>
    python LigandX.py convert  -i <optimized_dir>
    python LigandX.py engines                              # show engines
    python LigandX.py package  [DIR]                       # make pip/conda package

Packaging (suite style, single file):
    `python LigandX.py package my_pkg` writes a folder containing this same
    LigandX.py plus a pyproject.toml (entry point `ligandx`) and a conda
    meta.yaml, so the tool can be installed with `pip install my_pkg` or
    `conda build my_pkg` while staying a single-file program.

Changelog:
    v1.0.0 - first public release.

Missing options are asked interactively (unless --yes/-y is given, in which
case sensible defaults are used). Run `python LigandX.py <command> --help`
for the full list of flags of each subcommand.

Requirements:
    pip install rdkit pandas openpyxl
Optional:
    pip install meeko gemmi     (flexible PDBQT, recommended for AutoDock Vina)
    pip install requests        (without it the standard library is used)
    Open Babel (https://openbabel.org) for the MMFF94s/MMFF94/UFF/GAFF/Ghemical
    Open Babel engine, MOL2/PDBQT conversion and more formats:
        conda install -c conda-forge openbabel
      or pip install openbabel-wheel
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

__version__ = "1.0.0"
__codename__ = "Desmodus rotundus"
PROGRAM = "LigandX"

# ---------------------------------------------------------------------------
# Third-party imports
# ---------------------------------------------------------------------------

try:
    import requests
except Exception:  # pragma: no cover
    requests = None

try:
    import pandas as pd
except Exception:  # pragma: no cover
    pd = None

RDKIT_OK = False
try:
    import rdkit as _rdkit_pkg

    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, rdDistGeom, rdMolDescriptors

    _RDKIT_VERSION = getattr(_rdkit_pkg, "__version__", "") or Chem.rdBase.rdkitVersion
    RDKIT_OK = True
    RDLogger.DisableLog("rdApp.*")
except Exception:  # pragma: no cover
    RDKIT_OK = False
    _RDKIT_VERSION = ""

MEEKO_OK = False
try:
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    MEEKO_OK = True
except Exception:  # pragma: no cover
    MEEKO_OK = False

if os.name == "nt":  # pragma: no cover - enable ANSI escape codes on Windows consoles
    os.system("")

# The meeko import can re-enable RDKit's rdApp logs; make sure they stay
# disabled so SMILES classification never spams the console.
if RDKIT_OK:
    try:
        RDLogger.DisableLog("rdApp.*")
    except Exception:  # pragma: no cover
        pass


# ---------------------------------------------------------------------------
# Console output helpers (ANSI colors, disabled automatically when unsupported)
# ---------------------------------------------------------------------------


def _colors_enabled() -> bool:
    if os.environ.get("NO_COLOR"):
        return False
    if os.environ.get("TERM", "") == "dumb":
        return False
    try:
        if not sys.stdout.isatty():
            return False
    except Exception:
        return False
    if sys.platform == "win32":
        # Enable VT processing on modern Windows terminals.
        os.system("")
    return True


_COLORS = _colors_enabled()


class _C:
    RESET = "\033[0m" if _COLORS else ""
    BOLD = "\033[1m" if _COLORS else ""
    DIM = "\033[2m" if _COLORS else ""
    RED = "\033[31m" if _COLORS else ""
    GREEN = "\033[32m" if _COLORS else ""
    YELLOW = "\033[33m" if _COLORS else ""
    CYAN = "\033[36m" if _COLORS else ""
    MAGENTA = "\033[35m" if _COLORS else ""


def _say(tag: str, color: str, msg: str) -> None:
    print(f"{color}{tag}{_C.RESET} {msg}", flush=True)


def c_info(msg: str) -> None:
    _say("[ INFO ]", _C.CYAN, msg)


def c_ok(msg: str) -> None:
    _say("[  OK  ]", _C.GREEN, msg)


def c_warn(msg: str) -> None:
    _say("[ WARN ]", _C.YELLOW, msg)


def c_fail(msg: str) -> None:
    _say("[ FAIL ]", _C.RED, msg)


def c_title(msg: str) -> None:
    line = "=" * 72
    print(f"\n{_C.BOLD}{line}\n{msg.center(72)}\n{line}{_C.RESET}", flush=True)


def c_step(step: str, title: str, details: Sequence[str] = ()) -> None:
    line = "-" * 72
    print(f"\n{_C.BOLD}{line}", flush=True)
    print(f" {step}: {title}", flush=True)
    print(f"{line}{_C.RESET}", flush=True)
    for d in details:
        print(f"   {_C.DIM}{d}{_C.RESET}", flush=True)
    print("", flush=True)


def c_next_steps(lines: Iterable[str]) -> None:
    print(f"\n{_C.BOLD}NEXT STEPS{_C.RESET}", flush=True)
    for ln in lines:
        print(f"  {ln}", flush=True)


_STATUS_COLOR = {"OK": _C.GREEN, "FAIL": _C.RED, "WARN": _C.YELLOW, "SKIP": _C.DIM, "": ""}


def c_progress(idx: int, total: int, name: str, status: str, extra: str = "") -> None:
    """One-line progress report such as:  [ 12/25] aspirin ......... OK  ..."""
    width = max(1, len(str(total)))
    col = _STATUS_COLOR.get(status, "")
    print(
        f"  [{idx:>{width}}/{total}] {name:<30.30} {col}{status:<4.4}{_C.RESET} {extra}",
        flush=True,
    )


# ---------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------


class LigandXError(Exception):
    """Fatal, user-facing error."""


class PromptUnavailable(LigandXError):
    """Raised when an interactive question cannot be asked (stdin not a TTY)."""


# ---------------------------------------------------------------------------
# Rate limiting + HTTP with retries
# ---------------------------------------------------------------------------


class RateLimiter:
    """Thread-safe minimum-interval throttle (PubChem: max 5 requests/s)."""

    def __init__(self, min_interval: float):
        self.min_interval = max(0.0, float(min_interval))
        self._lock = threading.Lock()
        self._last = 0.0

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            delta = now - self._last
            if delta < self.min_interval:
                time.sleep(self.min_interval - delta)
            self._last = time.monotonic()


class _UrllibResponse:
    """Minimal requests-like response used when 'requests' is not installed."""

    def __init__(self, status: int, body: bytes, headers: Optional[Dict[str, str]]) -> None:
        self.status_code = status
        self.text = body.decode("utf-8", errors="replace")
        self.headers = {str(k).lower(): str(v) for k, v in (headers or {}).items()}

    def json(self):
        return json.loads(self.text)


def _urllib_request(method, url, *, headers, params, json_body, data, timeout):
    """Standard-library HTTP request returning a requests-like response."""
    if params:
        url = f"{url}{'&' if '?' in url else '?'}{urllib.parse.urlencode(params)}"
    body = None
    hdrs = {str(k): str(v) for k, v in (headers or {}).items()}
    if json_body is not None:
        body = json.dumps(json_body).encode("utf-8")
        hdrs.setdefault("Content-Type", "application/json")
    elif data is not None:
        body = urllib.parse.urlencode(data).encode("utf-8")
        hdrs.setdefault("Content-Type", "application/x-www-form-urlencoded")
    request = urllib.request.Request(url, data=body, method=method.upper(), headers=hdrs)
    try:
        with urllib.request.urlopen(request, timeout=timeout) as resp:
            return _UrllibResponse(resp.status, resp.read(), dict(resp.headers))
    except urllib.error.HTTPError as exc:  # non-2xx statuses are returned, not raised
        try:
            payload = exc.read()
        except Exception:
            payload = b""
        return _UrllibResponse(exc.code, payload, dict(exc.headers or {}))


def http_request(
    method: str,
    url: str,
    *,
    headers: Optional[Dict[str, str]] = None,
    params: Optional[Dict[str, Any]] = None,
    json_body: Optional[Dict[str, Any]] = None,
    data: Optional[Dict[str, Any]] = None,
    timeout: float = 30.0,
    limiter: Optional[RateLimiter] = None,
    retries: int = 3,
):
    """HTTP helper with throttling and exponential backoff on 5xx.

    Uses the 'requests' package when available and transparently falls back to
    the Python standard library (urllib) otherwise, so remote fetching works
    even in minimal environments.
    """
    last_exc: Optional[Exception] = None
    for attempt in range(retries + 1):
        if limiter is not None:
            limiter.wait()
        try:
            if requests is not None:
                resp = requests.request(
                    method,
                    url,
                    headers=headers,
                    params=params,
                    json=json_body,
                    data=data,
                    timeout=timeout,
                )
            else:
                resp = _urllib_request(
                    method, url, headers=headers, params=params,
                    json_body=json_body, data=data, timeout=timeout,
                )
            if resp.status_code in (500, 502, 503, 504) and attempt < retries:
                time.sleep(2.0 ** attempt)
                continue
            return resp
        except Exception as exc:
            last_exc = exc
            if attempt == retries:
                raise LigandXError(f"Network error contacting {url}: {exc}") from exc
            time.sleep(2.0 ** attempt)
    raise LigandXError(f"Network error contacting {url}: {last_exc}")


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------


def sanitize_filename(name: str, max_len: int = 80) -> str:
    """Turn an arbitrary string into a safe file name."""
    name = str(name).strip()
    name = re.sub(r"[^\w\-.]+", "_", name)
    name = name.strip("._")
    if not name:
        name = "molecule"
    return name[:max_len]


def timestamp_slug() -> str:
    return _dt.datetime.now().strftime("%Y%m%d_%H%M%S")


def molblock_dimension(molblock: str) -> int:
    """Return 3 or 2 for a MOL/SDF block according to its z coordinates."""
    lines = molblock.splitlines()
    if len(lines) < 5:
        return 0
    try:
        natoms = int(lines[3][0:3])
    except Exception:
        return 0
    zs = []
    for line in lines[4 : 4 + natoms]:
        if len(line) >= 30:
            try:
                zs.append(abs(float(line[20:30])))
            except Exception:
                return 0
    if not zs:
        return 0
    return 3 if max(zs) > 1e-3 else 2


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def safe_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def human_count(n_ok: int, n_fail: int) -> str:
    txt = f"{n_ok} succeeded"
    if n_fail:
        txt += f", {n_fail} failed"
    return txt


# ---------------------------------------------------------------------------
# Interactive prompt helpers (English-only CLI)
# ---------------------------------------------------------------------------


def _can_prompt() -> bool:
    try:
        return sys.stdin.isatty()
    except Exception:
        return False


def _readline(prompt: str) -> str:
    try:
        return input(prompt).strip()
    except EOFError:
        raise PromptUnavailable("No interactive input available.") from None


def _needs_tty() -> None:
    if not _can_prompt():
        raise PromptUnavailable(
            "This option was not provided on the command line and interactive "
            "input is not available. Re-run with the corresponding flag (see --help)."
        )


def ask_string(message: str, default: str = "", validator: Optional[Callable[[str], bool]] = None) -> str:
    _needs_tty()
    while True:
        suffix = f" [{default}]" if default else ""
        value = _readline(f"{_C.BOLD}?{_C.RESET} {message}{suffix}: ")
        if not value:
            value = default
        if validator and not validator(value):
            c_warn("Invalid value, please try again.")
            continue
        return value


def ask_int(message: str, default: int, lo: int = 1, hi: Optional[int] = None) -> int:
    _needs_tty()
    while True:
        raw = _readline(f"{_C.BOLD}?{_C.RESET} {message} [{default}]: ")
        if not raw:
            return default
        try:
            value = int(raw)
        except ValueError:
            c_warn("Please enter an integer.")
            continue
        if value < lo or (hi is not None and value > hi):
            c_warn(f"Please enter a value between {lo} and {hi or 'infinity'}.")
            continue
        return value


def ask_yes_no(message: str, default: bool = True) -> bool:
    _needs_tty()
    hint = "Y/n" if default else "y/N"
    while True:
        raw = _readline(f"{_C.BOLD}?{_C.RESET} {message} [{hint}]: ").lower()
        if not raw:
            return default
        if raw in ("y", "yes"):
            return True
        if raw in ("n", "no"):
            return False
        c_warn("Please answer y or n.")


def ask_choice(
    message: str,
    options: Sequence[Tuple[str, str]],
    default_value: Optional[str] = None,
) -> str:
    """Numbered menu. `options` is a list of (value, label)."""
    _needs_tty()
    print(f"\n{_C.BOLD}{message}{_C.RESET}")
    for i, (val, label) in enumerate(options, 1):
        marker = f"  {i}) {label}"
        if default_value is not None and val == default_value:
            print(f"{marker} {_C.DIM}(default){_C.RESET}")
        else:
            print(marker)
    while True:
        raw = _readline(f"{_C.BOLD}?{_C.RESET} Choose 1-{len(options)} [Enter = default]: ")
        if not raw:
            if default_value is not None:
                return default_value
            c_warn("No default available; please pick a number.")
            continue
        try:
            idx = int(raw)
        except ValueError:
            c_warn("Please enter a number.")
            continue
        if 1 <= idx <= len(options):
            return options[idx - 1][0]
        c_warn("Number out of range.")


def ask_multi_choice(
    message: str,
    options: Sequence[Tuple[str, str]],
    default_values: Sequence[str],
) -> List[str]:
    """Multi-select menu, answered with comma separated numbers or 'all'."""
    _needs_tty()
    print(f"\n{_C.BOLD}{message}{_C.RESET}")
    for i, (val, label) in enumerate(options, 1):
        marker = " *" if val in default_values else ""
        print(f"  {i}) {label}{marker}")
    print(f"  {_C.DIM}answer with numbers, e.g. 1,3 - 'all' selects everything{_C.RESET}")
    default_ids = ",".join(str(i) for i, (v, _) in enumerate(options, 1) if v in default_values)
    while True:
        raw = _readline(f"{_C.BOLD}?{_C.RESET} Selection [{default_ids or 'none'}]: ")
        if not raw:
            raw = default_ids
        if raw.lower() == "all":
            return [v for v, _ in options]
        picked: List[str] = []
        ok = True
        for tok in re.split(r"[,\s]+", raw.strip()):
            if not tok:
                continue
            if not tok.isdigit() or not (1 <= int(tok) <= len(options)):
                ok = False
                break
            val = options[int(tok) - 1][0]
            if val not in picked:
                picked.append(val)
        if ok and picked:
            return picked
        c_warn("Invalid selection; use numbers separated by commas.")


def ask_existing_path(message: str, default: str = "", kind: str = "either") -> Path:
    """`kind`: 'file', 'dir' or 'either'."""
    _needs_tty()
    while True:
        raw = ask_string(message, default=default)
        if not raw and not default:
            c_warn("Please type a path (or Ctrl+C to abort).")
            continue
        path = Path(raw).expanduser().resolve()
        if not path.exists():
            c_warn(f"Path does not exist: {path}")
            continue
        if kind == "file" and not path.is_file():
            c_warn("Please provide a file, not a directory.")
            continue
        if kind == "dir" and not path.is_dir():
            c_warn("Please provide a directory.")
            continue
        return path


def ask_out_dir(message: str, default: str) -> Path:
    _needs_tty()
    raw = ask_string(message, default=default)
    return Path(raw).expanduser().resolve()


def ask_folder_name(message: str, default: str) -> str:
    while True:
        name = ask_string(message, default=default)
        if name in (".", "..") or "/" in name or "\\" in name or not name.strip():
            c_warn("Folder names cannot contain path separators or be empty.")
            continue
        return sanitize_filename(name, max_len=60)


def confirm_plan(lines: Sequence[str]) -> None:
    """Show a short summary of what will be done and ask for confirmation."""
    print(f"\n{_C.BOLD}PLAN{_C.RESET}")
    for ln in lines:
        print(f"  - {ln}")
    ask_yes_no("Proceed?", True)


# ===========================================================================
# Data records shared between stages
# ===========================================================================


@dataclass
class CompoundRecord:
    """One ligand coming from the input table / SMILES files."""

    query_id: str
    id_kind: str = ""  # numeric | chembl | smiles | name | inchikey | local
    name: str = ""
    source: str = ""  # pubchem | chemspider | chembl | smiles
    smiles: str = ""
    structure_text: str = ""
    structure_format: str = ""  # sdf | mol | smi
    dimension: int = 0  # 0 unknown, 2 or 3
    properties: Dict[str, Any] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    status: str = "pending"  # pending | ok | error
    message: str = ""

    @property
    def id_tag(self) -> str:
        """Short source-specific tag used in file names, e.g. CID2244."""
        sid = self.properties.get("source_id")
        if sid:
            return sanitize_filename(str(sid), max_len=40)
        qid = str(self.query_id)
        if not self.source or self.source == "smiles":
            return sanitize_filename(qid, max_len=40)
        prefix = {
            "pubchem": "CID",
            "chemspider": "CSID",
            "chembl": "",
        }.get(self.source, "")
        if self.source == "chembl":
            return sanitize_filename(qid, max_len=40)
        if self.id_kind == "numeric" and prefix:
            return f"{prefix}{qid}"
        return f"{prefix}{sanitize_filename(qid, max_len=40)}" if prefix else sanitize_filename(qid, 40)

    @property
    def out_stem(self) -> str:
        """File stem for this record: <name>__<id_tag> or just <name>/<id_tag>."""
        nm = sanitize_filename(self.name, max_len=50) if self.name else ""
        qid = sanitize_filename(str(self.query_id), 50)
        if self.source == "smiles":
            # SMILES strings are long and ugly in file names: prefer the name alone
            if nm and nm.lower() != qid.lower():
                return nm
            return sanitize_filename(str(self.query_id), max_len=40)
        if nm and nm.lower() != self.id_tag.lower():
            return f"{nm}__{self.id_tag}"
        return self.id_tag


@dataclass
class MoleculeResult:
    """Result of one molecule in one stage (used for CSV reports)."""

    name: str
    query_id: str = ""
    stage: str = ""
    status: str = "ok"  # ok | error
    message: str = ""
    source: str = ""
    source_id: str = ""
    smiles: str = ""
    structure_format: str = ""
    dimension: int = 0
    engine: str = ""
    force_field: str = ""
    energy: Optional[float] = None
    converged: str = ""
    conformers: int = 1
    outputs: Dict[str, str] = field(default_factory=dict)
    props: Dict[str, Any] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)

    def energy_str(self) -> str:
        return f"{self.energy:.4f}" if self.energy is not None else ""


# ===========================================================================
# Input detection: identifier classification + tables + SMILES files
# ===========================================================================

TABLE_EXTENSIONS = {".csv", ".tsv", ".txt", ".xlsx", ".xls"}
SMILES_EXTENSIONS = {".smi", ".smiles"}
STRUCTURE_EXTENSIONS = {".sdf", ".sd", ".mol", ".mol2"}

_COLUMN_HINTS: Dict[str, List[str]] = {
    "pubchem": ["pubchem", "cid", "pcid"],
    "chembl": ["chembl"],
    "chemspider": ["chemspider", "csid"],
    "smiles": ["smiles", "smile", "canonical"],
    "name": ["name", "title", "compound", "ligand", "drug", "molecule"],
}

_INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
_CHEMBL_RE = re.compile(r"^CHEMBL\d{1,12}$", re.IGNORECASE)


def classify_ids(values: Sequence[Any]) -> Tuple[str, str]:
    """Guess what a column of identifiers contains.

    Returns (id_kind, human description):
        numeric  -> integer database IDs (PubChem CIDs or ChemSpider record IDs)
        chembl   -> ChEMBL molecule IDs (CHEMBLxxxx)
        smiles   -> raw SMILES strings
        inchikey -> InChIKeys
        name     -> chemical names / free text
        unknown  -> empty / undecidable
    """
    vals = [str(v).strip() for v in values if str(v).strip() not in ("", "nan", "None", "NaN")]
    if not vals:
        return "unknown", "empty column"
    sample = vals[:200]
    if all(v.isdigit() for v in sample):
        return "numeric", "integer database IDs (PubChem CIDs or ChemSpider record IDs)"
    if all(_CHEMBL_RE.match(v) for v in sample):
        return "chembl", "ChEMBL molecule IDs"
    if all(_INCHIKEY_RE.match(v) for v in sample):
        return "inchikey", "InChIKeys"
    if RDKIT_OK:
        valid = 0
        for v in sample:
            try:
                if Chem.MolFromSmiles(v) is not None:
                    valid += 1
            except Exception:
                pass
        if valid >= 0.8 * len(sample):
            return "smiles", "SMILES strings"
    return "name", "chemical names (free text)"


def detect_id_candidates(df: "pd.DataFrame") -> List[Dict[str, Any]]:
    """Score every column of a table as a possible identifier column."""
    candidates: List[Dict[str, Any]] = []
    for col in df.columns:
        series = df[col].dropna().astype(str)
        kind, detail = classify_ids(series.head(100))
        col_lc = str(col).lower()
        hint = "none"
        for key, words in _COLUMN_HINTS.items():
            if any(w in col_lc for w in words):
                hint = key
                break
        score = 0
        if kind != "unknown":
            score += 2
        if hint != "none":
            score += 1
        if hint == kind and kind != "unknown":
            score += 3
        if hint == "smiles" and kind == "smiles":
            score += 2
        # A column named like a database ID column whose content is numeric
        # (PubChem CIDs / ChemSpider record IDs are integers) is a strong signal.
        if hint in ("pubchem", "chemspider") and kind == "numeric":
            score += 4
        sample_vals = series.head(3).tolist()
        candidates.append(
            {
                "column": str(col),
                "kind": kind,
                "detail": detail,
                "score": score,
                "samples": sample_vals,
            }
        )
    candidates.sort(key=lambda c: c["score"], reverse=True)
    return candidates


def load_table(path: Path) -> "pd.DataFrame":
    """Load CSV/TSV/TXT/XLSX into a DataFrame."""
    if pd is None:
        raise LigandXError("pandas is required to read tables (pip install pandas).")
    suffix = path.suffix.lower()
    if suffix in (".xlsx", ".xls"):
        try:
            return pd.read_excel(path)
        except ImportError as exc:
            raise LigandXError(
                f"Reading {path.suffix} files needs an extra package: "
                "pip install openpyxl (.xlsx) or pip install xlrd (.xls)"
            ) from exc
        except Exception as exc:
            raise LigandXError(f"Could not read Excel file {path}: {exc}") from exc
    # CSV / TSV / TXT with automatic delimiter detection
    with open(path, "r", encoding="utf-8-sig", errors="replace") as fh:
        first_lines = [fh.readline() for _ in range(3)]
    try:
        import csv as _csv

        dialect = _csv.Sniffer().sniff("\n".join(first_lines), delimiters=",\t;|")
        sep = dialect.delimiter
    except Exception:
        sep = "\t" if first_lines[0].count("\t") > first_lines[0].count(",") else ","
    try:
        return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    except Exception as exc:
        raise LigandXError(f"Could not read table {path}: {exc}") from exc


def parse_smiles_file(path: Path) -> List[CompoundRecord]:
    """Parse a .smi/.smiles file: one 'SMILES [name]' per line (name optional)."""
    records: List[CompoundRecord] = []
    with open(path, "r", encoding="utf-8-sig", errors="replace") as fh:
        for line_no, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            smiles = parts[0]
            name = sanitize_filename(" ".join(parts[1:])) if len(parts) > 1 else path.stem
            if not name:
                name = f"{path.stem}_{line_no}"
            records.append(
                CompoundRecord(
                    query_id=smiles, name=name, id_kind="smiles",
                    smiles=smiles, structure_format="smi",
                )
            )
    return records


def _looks_like_smiles_table(df: "pd.DataFrame") -> bool:
    for col in df.columns:
        kind, _ = classify_ids(df[col].dropna().astype(str).head(50))
        if kind == "smiles":
            return True
    return False


@dataclass
class InputSpec:
    """What was found in the user-provided input path."""

    input_path: Path
    mode: str  # 'table' | 'smiles' | 'structures'
    df: Optional["pd.DataFrame"] = None
    records: List[CompoundRecord] = field(default_factory=list)
    structure_files: List[Path] = field(default_factory=list)
    table_path: Optional[Path] = None


def gather_input(input_path: Path, interactive: bool = True) -> InputSpec:
    """Inspect the user input (directory or file) and classify its contents."""
    tables: List[Path] = []
    smiles_files: List[Path] = []
    structures: List[Path] = []

    if input_path.is_dir():
        for path in sorted(input_path.rglob("*")):
            if path.is_file():
                sfx = path.suffix.lower()
                if sfx in STRUCTURE_EXTENSIONS:
                    structures.append(path)
                elif sfx in SMILES_EXTENSIONS:
                    smiles_files.append(path)
                elif sfx in TABLE_EXTENSIONS:
                    tables.append(path)
    else:
        sfx = input_path.suffix.lower()
        if sfx in STRUCTURE_EXTENSIONS:
            structures.append(input_path)
        elif sfx in SMILES_EXTENSIONS:
            smiles_files.append(input_path)
        elif sfx in TABLE_EXTENSIONS:
            tables.append(input_path)
        else:
            raise LigandXError(
                f"Unsupported input file type '{input_path.suffix}'. Supported: "
                + ", ".join(sorted(TABLE_EXTENSIONS | SMILES_EXTENSIONS | STRUCTURE_EXTENSIONS))
            )

    # Structures already present locally -> no remote fetch needed.
    if structures and not tables and not smiles_files:
        c_info(f"Found {len(structures)} structure file(s) already on disk - remote fetching not needed.")
        return InputSpec(input_path=input_path, mode="structures", structure_files=structures)

    if tables:
        if len(tables) > 1 and interactive:
            options = [(str(t), str(t.relative_to(input_path if input_path.is_dir() else t.parent)))
                       for t in tables]
            chosen = ask_choice("Several tables found - which one contains your ligands?", options)
            table_path = Path(chosen)
        else:
            table_path = tables[0]
        if len(tables) > 1 and not interactive:
            c_info(f"Several tables found; using the first one: {table_path.name}")
        df = load_table(table_path)
        c_info(f"Read table: {table_path} ({len(df)} rows, {len(df.columns)} columns)")
        return InputSpec(input_path=input_path, mode="table", df=df, table_path=table_path)

    if smiles_files:
        records: List[CompoundRecord] = []
        for sf in smiles_files:
            recs = parse_smiles_file(sf)
            # avoid duplicated names across files
            seen = {r.name for r in records}
            for r in recs:
                if r.name in seen:
                    r.name = f"{sanitize_filename(sf.stem)}_{r.name}"
                records.append(r)
        if not records:
            raise LigandXError(f"No SMILES could be read from {input_path}.")
        c_info(f"Read {len(smiles_files)} SMILES file(s) with {len(records)} molecule(s).")
        return InputSpec(input_path=input_path, mode="smiles", records=records)

    raise LigandXError(
        f"No supported input files found inside: {input_path}\n"
        "Expected a table (CSV/TSV/TXT/XLSX), .smi/.smiles files or .sdf/.mol/.mol2 structures."
    )


def records_from_table(
    df: "pd.DataFrame",
    id_column: str,
    name_column: Optional[str],
    source_key: str,
) -> Tuple[List[CompoundRecord], str]:
    """Build CompoundRecords from the chosen table column."""
    kind, _ = classify_ids(df[id_column].dropna().astype(str).head(200))
    records: List[CompoundRecord] = []
    seen_ids: set = set()
    for _, row in df.iterrows():
        qid = str(row[id_column]).strip()
        if not qid or qid.lower() in ("nan", "none"):
            continue
        name = ""
        if name_column and name_column in df.columns:
            name = str(row[name_column]).strip()
        rec = CompoundRecord(query_id=qid, name=name, id_kind=kind)
        if source_key and source_key != "smiles":
            rec.source = source_key
        # unique query ids for repeated entries
        if qid in seen_ids:
            rec.query_id = qid
            rec.notes.append("duplicated identifier in input table")
        seen_ids.add(qid)
        records.append(rec)
    if not records:
        raise LigandXError(f"Column '{id_column}' does not contain any usable identifier.")
    return records, kind


# ===========================================================================
# Remote compound sources (PubChem / ChemSpider / ChEMBL / local SMILES)
# ===========================================================================

PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUBCHEM_PROPS = (
    "MolecularFormula,MolecularWeight,CanonicalSMILES,IUPACName,InChIKey,"
    "XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,Charge"
)
CHEMSPIDER_BASE = "https://api.rsc.org/compounds/v1"
CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"

PUBCHEM_LIMITER = RateLimiter(0.25)   # PubChem allows at most 5 requests/second
CHEMSPIDER_LIMITER = RateLimiter(0.35)
CHEMBL_LIMITER = RateLimiter(0.10)

# Normalized property keys shared by every source (used in the CSV report)
PROP_KEYS = (
    "source_id", "canonical_smiles", "iupac_name", "formula", "molecular_weight",
    "xlogp", "tpsa", "hbd", "hba", "rotatable_bonds", "inchikey",
)


def _pubchem_domain(record: CompoundRecord) -> Tuple[str, str]:
    """Map a record to its PubChem PUG-REST input domain."""
    kind, qid = record.id_kind, str(record.query_id)
    if kind == "numeric":
        return "cid", qid
    if kind == "smiles":
        return "smiles", urllib.parse.quote(qid, safe="")
    if kind == "inchikey":
        return "inchikey", qid
    return "name", urllib.parse.quote(qid, safe="")


def fetch_pubchem(record: CompoundRecord, dimension: str = "auto") -> CompoundRecord:
    """Download properties + structure (SDF, 3D preferred) from PubChem PUG-REST."""
    domain, ident = _pubchem_domain(record)
    record.source = "pubchem"

    props_url = f"{PUBCHEM_BASE}/compound/{domain}/{ident}/property/{PUBCHEM_PROPS}/JSON"
    resp = http_request("GET", props_url, limiter=PUBCHEM_LIMITER)
    if resp.status_code == 404:
        record.status = "error"
        record.message = "not found in PubChem"
        return record
    if resp.status_code != 200:
        record.status = "error"
        record.message = f"PubChem properties request failed (HTTP {resp.status_code}): {resp.text[:180]}"
        return record
    try:
        data = resp.json()["PropertyTable"]["Properties"][0]
    except Exception:
        record.status = "error"
        record.message = "unexpected PubChem properties response"
        return record

    record.properties.update(
        {
            "source_id": f"CID{data.get('CID', '')}",
            "canonical_smiles": data.get("CanonicalSMILES", ""),
            "iupac_name": data.get("IUPACName", ""),
            "formula": data.get("MolecularFormula", ""),
            "molecular_weight": data.get("MolecularWeight", ""),
            "xlogp": data.get("XLogP", ""),
            "tpsa": data.get("TPSA", ""),
            "hbd": data.get("HBondDonorCount", ""),
            "hba": data.get("HBondAcceptorCount", ""),
            "rotatable_bonds": data.get("RotatableBondCount", ""),
            "inchikey": data.get("InChIKey", ""),
        }
    )
    record.smiles = str(data.get("CanonicalSMILES", ""))
    if not record.name:
        if record.id_kind == "name":
            record.name = str(record.query_id)
        else:
            record.name = f"PubChem_{data.get('CID', record.query_id)}"

    # Structure: 3D record first, fall back to 2D when unavailable.
    want_3d = dimension in ("auto", "3d")
    for record_type in (["3d", "2d"] if want_3d else ["2d"]):
        sdf_url = f"{PUBCHEM_BASE}/compound/{domain}/{ident}/record/SDF/?record_type={record_type}"
        resp = http_request("GET", sdf_url, limiter=PUBCHEM_LIMITER)
        if resp.status_code == 200 and ("V2000" in resp.text or "V3000" in resp.text):
            if record_type == "2d" and want_3d:
                record.notes.append(
                    "no 3D record in PubChem; 2D structure downloaded "
                    "(3D coordinates will be generated during optimization)"
                )
            record.structure_text = resp.text
            record.structure_format = "sdf"
            record.dimension = molblock_dimension(resp.text)
            record.status = "ok"
            return record
        if resp.status_code == 404:
            continue
        if resp.status_code == 200:
            # 200 but the body is not a molfile (usually a JSON Fault)
            detail = ""
            try:
                fault = resp.json().get("Fault", {})
                detail = " - " + str(fault.get("Message", ""))[:120] if fault else ""
            except Exception:
                pass
            record.status = "error"
            record.message = f"PubChem returned no SDF record{detail}"
            return record
        record.status = "error"
        record.message = f"PubChem SDF request failed (HTTP {resp.status_code})"
        return record

    record.status = "error"
    record.message = "no structure record found in PubChem"
    return record


def _chemspider_resolve(ident: str, kind: str, api_key: str) -> Optional[int]:
    """Resolve a name or SMILES to a ChemSpider record ID via /filter endpoints."""
    headers = {"apikey": api_key, "Content-Type": "application/json"}
    if kind == "smiles":
        url = f"{CHEMSPIDER_BASE}/filter/smiles"
        body: Dict[str, Any] = {"smiles": ident}
    else:
        url = f"{CHEMSPIDER_BASE}/filter/name"
        body = {"name": ident, "orderBy": "record_id", "orderDirection": "ascending"}
    resp = http_request("POST", url, headers=headers, json_body=body,
                        limiter=CHEMSPIDER_LIMITER)
    if resp.status_code in (401, 403):
        raise LigandXError("ChemSpider rejected the API key (check your RSC key).")
    if resp.status_code != 200:
        raise LigandXError(
            f"ChemSpider filter request failed (HTTP {resp.status_code}): {resp.text[:200]}"
        )
    data = resp.json()
    query_id = data.get("transaction_id") or data.get("query_id") or data.get("id")
    if not query_id:
        raise LigandXError(f"ChemSpider filter response missing transaction id: {data}")

    deadline = time.time() + 60.0
    while time.time() < deadline:
        resp = http_request("GET", f"{CHEMSPIDER_BASE}/filter/{query_id}/status",
                            headers=headers, limiter=CHEMSPIDER_LIMITER)
        if resp.status_code != 200:
            break
        status = resp.json().get("status", "")
        if status == "Complete":
            break
        time.sleep(1.0)
    resp = http_request("GET", f"{CHEMSPIDER_BASE}/filter/{query_id}/results",
                        headers=headers, params={"start": 0, "count": 5},
                        limiter=CHEMSPIDER_LIMITER)
    if resp.status_code != 200:
        raise LigandXError(
            f"ChemSpider results request failed (HTTP {resp.status_code}): {resp.text[:200]}"
        )
    results = resp.json().get("results", []) if resp.headers.get("content-type", "").startswith(
        "application/json"
    ) else []
    if not results:
        return None
    try:
        return int(results[0])
    except (TypeError, ValueError):
        return None


def fetch_chemspider(record: CompoundRecord, api_key: str, dimension: str = "auto") -> CompoundRecord:
    """Download details + MOL file from the RSC ChemSpider API (needs API key)."""
    record.source = "chemspider"
    headers = {"apikey": api_key}

    csid: Optional[int]
    if record.id_kind == "numeric" and str(record.query_id).isdigit():
        csid = int(record.query_id)
    else:
        try:
            csid = _chemspider_resolve(str(record.query_id), record.id_kind, api_key)
        except LigandXError as exc:
            record.status = "error"
            record.message = str(exc)[:250]
            return record
        if csid is None:
            record.status = "error"
            record.message = "not found in ChemSpider"
            return record

    resp = http_request("GET", f"{CHEMSPIDER_BASE}/records/{csid}/details",
                        headers=headers, limiter=CHEMSPIDER_LIMITER)
    if resp.status_code == 404:
        record.status = "error"
        record.message = f"ChemSpider record {csid} not found"
        return record
    if resp.status_code != 200:
        record.status = "error"
        record.message = f"ChemSpider details failed (HTTP {resp.status_code}): {resp.text[:180]}"
        return record
    details = resp.json()
    record.properties.update(
        {
            "source_id": f"CSID{csid}",
            "canonical_smiles": details.get("smiles", ""),
            "iupac_name": details.get("common_name", ""),
            "formula": details.get("formula", ""),
            "molecular_weight": details.get("molecular_weight") or details.get("average_mass", ""),
            "inchikey": details.get("inchikey", ""),
        }
    )
    record.smiles = str(details.get("smiles", ""))

    resp = http_request("GET", f"{CHEMSPIDER_BASE}/records/{csid}/mol",
                        headers=headers, limiter=CHEMSPIDER_LIMITER)
    if resp.status_code != 200 or "V2000" not in resp.text:
        record.status = "error"
        record.message = f"ChemSpider MOL download failed (HTTP {resp.status_code})"
        return record
    record.structure_text = resp.text
    record.structure_format = "mol"
    record.dimension = molblock_dimension(resp.text)
    if record.dimension == 2:
        record.notes.append("2D structure from ChemSpider; 3D will be generated during optimization")
    if not record.name:
        record.name = f"ChemSpider_{csid}"
    record.status = "ok"
    return record


def _fetch_chembl_molecule_json(ident: str) -> Optional[Dict[str, Any]]:
    headers = {"Accept": "application/json"}
    if _CHEMBL_RE.match(ident):
        resp = http_request(
            "GET", f"{CHEMBL_BASE}/molecule/{ident.upper()}.json",
            headers=headers, limiter=CHEMBL_LIMITER,
        )
        if resp.status_code == 404:
            return None
        if resp.status_code != 200:
            raise LigandXError(
                f"ChEMBL request failed (HTTP {resp.status_code}): {resp.text[:180]}"
            )
        return resp.json()
    # Name lookup: exact preferred name first, then partial match.
    for filter_name in ("pref_name__iexact", "pref_name__icontains"):
        resp = http_request(
            "GET", f"{CHEMBL_BASE}/molecule.json",
            headers=headers,
            params={filter_name: ident},
            limiter=CHEMBL_LIMITER,
        )
        if resp.status_code != 200:
            continue
        molecules = resp.json().get("molecules", [])
        if molecules:
            return molecules[0]
    return None


def fetch_chembl(record: CompoundRecord, dimension: str = "auto") -> CompoundRecord:
    """Download molecule data (2D molfile + properties) from the ChEMBL API."""
    record.source = "chembl"
    try:
        mol_data = _fetch_chembl_molecule_json(str(record.query_id).strip())
    except LigandXError as exc:
        record.status = "error"
        record.message = str(exc)[:250]
        return record
    if mol_data is None:
        record.status = "error"
        record.message = "not found in ChEMBL"
        return record

    structures = mol_data.get("molecule_structures") or {}
    molfile = structures.get("molfile") or ""
    if not molfile:
        record.status = "error"
        record.message = "ChEMBL record has no molfile"
        return record

    chembl_id = mol_data.get("molecule_chembl_id", record.query_id)
    props = mol_data.get("molecule_properties") or {}
    record.properties.update(
        {
            "source_id": chembl_id,
            "canonical_smiles": structures.get("canonical_smiles", ""),
            "formula": props.get("molecular_formula", ""),
            "molecular_weight": props.get("full_mwt", ""),
            "xlogp": props.get("alogp", ""),
            "hbd": props.get("hbd", ""),
            "hba": props.get("hba", ""),
            "rotatable_bonds": props.get("rtb", ""),
            "inchikey": structures.get("standard_inchi_key", ""),
        }
    )
    record.smiles = str(structures.get("canonical_smiles", ""))
    record.structure_text = molfile
    record.structure_format = "mol"
    record.dimension = molblock_dimension(molfile)
    if record.dimension == 2:
        record.notes.append("2D molfile from ChEMBL; 3D will be generated during optimization")
    pref = mol_data.get("pref_name") or ""
    if not record.name:
        record.name = str(pref) if pref else chembl_id
    record.status = "ok"
    return record


def fetch_local_smiles(record: CompoundRecord, dimension: str = "auto") -> CompoundRecord:
    """'Source' for tables whose identifiers are already valid SMILES."""
    record.source = "smiles"
    if not RDKIT_OK:
        raise LigandXError("RDKit is required to interpret SMILES (pip install rdkit).")
    mol = Chem.MolFromSmiles(record.query_id)
    if mol is None:
        record.status = "error"
        record.message = "invalid SMILES"
        return record
    record.smiles = record.query_id
    record.structure_text = record.query_id
    record.structure_format = "smi"
    record.dimension = 0
    record.properties.update(
        {
            "source_id": "",
            "canonical_smiles": Chem.MolToSmiles(mol),
            "formula": rdMolDescriptors.CalcMolFormula(mol),
            "molecular_weight": f"{rdMolDescriptors.CalcExactMolWt(mol):.3f}",
        }
    )
    if not record.name:
        record.name = record.query_id
    record.status = "ok"
    return record


# Source registry: key -> metadata. `needs_key` marks sources requiring an API key.
SOURCES: Dict[str, Dict[str, Any]] = {
    "pubchem": {
        "label": "PubChem (NCBI)",
        "needs_key": False,
    },
    "chemspider": {
        "label": "ChemSpider (RSC)",
        "needs_key": True,
    },
    "chembl": {
        "label": "ChEMBL (EMBL-EBI)",
        "needs_key": False,
    },
    "smiles": {
        "label": "Local SMILES (no network)",
        "needs_key": False,
    },
}

# Which sources make sense for each detected identifier kind (first = default).
SOURCE_CHOICES_FOR_KIND: Dict[str, List[Tuple[str, str]]] = {
    "numeric": [
        ("pubchem", "PubChem - treat the integers as PubChem CIDs"),
        ("chemspider", "ChemSpider - treat the integers as ChemSpider record IDs"),
    ],
    "chembl": [
        ("chembl", "ChEMBL - the identifiers are CHEMBLxxx molecule IDs"),
    ],
    "smiles": [
        ("smiles", "Build the structures locally from these SMILES (no network)"),
        ("pubchem", "PubChem - exact-structure search using each SMILES"),
        ("chemspider", "ChemSpider - structure search using each SMILES"),
    ],
    "name": [
        ("pubchem", "PubChem - search each identifier as a compound name"),
        ("chembl", "ChEMBL - search each identifier as a preferred name"),
        ("chemspider", "ChemSpider - search each identifier as a name"),
    ],
    "inchikey": [
        ("pubchem", "PubChem - lookup by InChIKey"),
    ],
}


def run_fetcher(source_key: str, record: CompoundRecord, dimension: str, api_key: str) -> CompoundRecord:
    """Dispatch one record to the chosen remote source."""
    if source_key == "pubchem":
        return fetch_pubchem(record, dimension)
    if source_key == "chemspider":
        return fetch_chemspider(record, api_key, dimension)
    if source_key == "chembl":
        return fetch_chembl(record, dimension)
    if source_key == "smiles":
        return fetch_local_smiles(record, dimension)
    raise LigandXError(f"Unknown source '{source_key}'.")


# ===========================================================================
# Engine detection (RDKit / Open Babel / Meeko)
# ===========================================================================

RDKIT_FORCE_FIELDS = ["mmff94s", "mmff94", "uff"]
OBABEL_FORCE_FIELDS = ["mmff94s", "mmff94", "uff", "gaff", "ghemical"]
# Open Babel expects capitalized force field names on its command line.
OBABEL_FF_NAMES = {
    "mmff94s": "MMFF94s", "mmff94": "MMFF94", "uff": "UFF",
    "gaff": "GAFF", "ghemical": "Ghemical",
}


def detect_engines() -> Dict[str, Dict[str, Any]]:
    """Detect available chemistry engines (cached on first call)."""
    global _ENGINES_CACHE
    if _ENGINES_CACHE is not None:
        return _ENGINES_CACHE
    engines: Dict[str, Dict[str, Any]] = {}

    engines["rdkit"] = {
        "available": RDKIT_OK,
        "version": _RDKIT_VERSION,
        "detail": "" if RDKIT_OK else "install with: pip install rdkit",
        "force_fields": RDKIT_FORCE_FIELDS if RDKIT_OK else [],
    }

    obabel_bin = shutil.which("obabel")
    version = ""
    if obabel_bin:
        try:
            out = subprocess.run(
                [obabel_bin, "-V"], capture_output=True, text=True, timeout=20
            )
            version = (out.stdout or out.stderr).split(" -- ")[0].strip()
        except Exception:
            version = ""
    engines["openbabel"] = {
        "available": bool(obabel_bin),
        "version": version,
        "bin": obabel_bin or "",
        "detail": "" if obabel_bin else "install with: conda install -c conda-forge openbabel  (or pip install openbabel-wheel)",
        "force_fields": OBABEL_FORCE_FIELDS if obabel_bin else [],
    }

    engines["meeko"] = {
        "available": MEEKO_OK,
        "version": "",
        "detail": "" if MEEKO_OK else "install with: pip install meeko gemmi (recommended for PDBQT)",
    }
    _ENGINES_CACHE = engines
    return engines


_ENGINES_CACHE: Optional[Dict[str, Dict[str, Any]]] = None


def require_rdkit() -> None:
    if not RDKIT_OK:
        raise LigandXError(
            "RDKit is required for this step (pip install rdkit or "
            "conda install -c conda-forge rdkit)."
        )


def obabel_binary() -> str:
    engines = detect_engines()
    if not engines["openbabel"]["available"]:
        raise LigandXError(
            "Open Babel was selected but the 'obabel' executable was not found.\n"
            "Install it with: conda install -c conda-forge openbabel  (or pip install openbabel-wheel)"
        )
    return str(engines["openbabel"]["bin"])


# ===========================================================================
# Built-in MOL2 writer (SYBYL atom types) - used by the RDKit engine
# ===========================================================================

# Hybridization enum values are only used by the built-in MOL2/PDBQT writers,
# which always run behind require_rdkit(). They are guarded so that the module
# imports cleanly (and its menus work) even when RDKit is not installed.
if RDKIT_OK:
    SP = Chem.HybridizationType.SP
    SP2 = Chem.HybridizationType.SP2
    SP3 = Chem.HybridizationType.SP3
    UNSPECIFIED = Chem.HybridizationType.UNSPECIFIED
else:  # never dereferenced without RDKit; prevents NameError at import time
    SP = SP2 = SP3 = UNSPECIFIED = None

_MMFF_VARIANTS = {"mmff94s": "MMFF94s", "mmff94": "MMFF94"}


def _has_double_bond(atom) -> bool:
    return any(b.GetBondTypeAsDouble() >= 2.0 for b in atom.GetBonds())


def _bond_order_to(atom, other_z: int) -> bool:
    """True if `atom` has a neighbor with atomic number `other_z` via a double bond."""
    for b in atom.GetBonds():
        if b.GetBondTypeAsDouble() >= 2.0:
            other = b.GetOtherAtom(atom)
            if other.GetAtomicNum() == other_z:
                return True
    return False


def _is_amide_nitrogen(atom) -> bool:
    """N single-bonded to a carbonyl carbon (C=O or C=S)."""
    if atom.GetSymbol() != "N" or atom.GetIsAromatic():
        return False
    for b in atom.GetBonds():
        if b.GetBondType() == Chem.BondType.SINGLE:
            other = b.GetOtherAtom(atom)
            if other.GetSymbol() == "C" and not other.GetIsAromatic():
                if _bond_order_to(other, 8) or _bond_order_to(other, 16):
                    return True
    return False


def _is_carboxylate_oxygen(atom) -> bool:
    """O of a COO- group: charged O, or double-bonded O to a carbon bearing O-."""
    if atom.GetSymbol() != "O":
        return False
    if atom.GetFormalCharge() < 0:
        return True
    if _bond_order_to(atom, 6):
        carbon = None
        for b in atom.GetBonds():
            if b.GetBondTypeAsDouble() >= 2.0 and b.GetOtherAtom(atom).GetSymbol() == "C":
                carbon = b.GetOtherAtom(atom)
                break
        if carbon is not None:
            for nb in carbon.GetNeighbors():
                if nb.GetSymbol() == "O" and nb.GetIdx() != atom.GetIdx() and nb.GetFormalCharge() < 0:
                    return True
    return False


def _n_double_bonded_oxygens(atom) -> int:
    count = 0
    for b in atom.GetBonds():
        if b.GetBondTypeAsDouble() >= 2.0 and b.GetOtherAtom(atom).GetSymbol() == "O":
            count += 1
    return count


def sybyl_atom_type(atom) -> str:
    """Assign a SYBYL atom type following the conventions used by Open Babel."""
    el = atom.GetSymbol()
    hybrid = atom.GetHybridization()

    if el == "C":
        if atom.GetIsAromatic():
            return "C.ar"
        # guanidinium / amidinium central carbon (C bonded to >= 2 N, sp2)
        n_neighbors = sum(1 for nb in atom.GetNeighbors() if nb.GetSymbol() == "N")
        o_s_neighbors = sum(1 for nb in atom.GetNeighbors() if nb.GetSymbol() in ("O", "S"))
        if n_neighbors >= 2 and o_s_neighbors == 0 and hybrid == SP2:
            return "C.cat"
        if hybrid == SP2:
            return "C.2"
        if hybrid == SP:
            return "C.1"
        return "C.3"

    if el == "N":
        if atom.GetIsAromatic():
            return "N.ar"
        if atom.GetFormalCharge() > 0 and hybrid == SP3:
            return "N.4"
        if hybrid == SP:
            return "N.1"
        if _is_amide_nitrogen(atom):
            return "N.am"
        if hybrid == SP2:
            if _has_double_bond(atom):
                return "N.2"
            return "N.pl3"
        return "N.3"

    if el == "O":
        if atom.GetIsAromatic():
            return "O.2"
        if _is_carboxylate_oxygen(atom):
            return "O.co2"
        if _has_double_bond(atom):
            return "O.2"
        return "O.3"

    if el == "S":
        if _n_double_bonded_oxygens(atom) >= 2:
            return "S.O2"
        if _n_double_bonded_oxygens(atom) == 1:
            return "S.O"
        if atom.GetIsAromatic() or _has_double_bond(atom):
            return "S.2"
        return "S.3"

    if el == "P":
        return "P.3"

    if el == "H":
        return "H"

    # Halogens, metals and everything else keep the plain element symbol.
    return el


def _sybyl_bond_type(bond, mol_types: Dict[int, str]) -> str:
    if bond.GetIsAromatic():
        return "ar"
    order = int(round(bond.GetBondTypeAsDouble()))
    if order == 1:
        begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        t1, t2 = mol_types.get(begin, ""), mol_types.get(end, "")
        if {t1, t2} == {"N.am", "C.2"}:
            return "am"
    return str(order)


def _compute_charges(mol, mode: str) -> Tuple[List[float], str]:
    """Partial charges: 'gasteiger' | 'mmff' | 'none' -> (charges, charge_type)."""
    n = mol.GetNumAtoms()
    if mode == "none":
        return [0.0] * n, "NO_CHARGES"
    if mode == "mmff":
        try:
            props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
            if props is not None:
                return [props.GetMMFFPartialCharge(i) for i in range(n)], "USER_CHARGES"
            c_warn("MMFF charges unavailable; falling back to Gasteiger.")
        except Exception:
            c_warn("MMFF charges failed; falling back to Gasteiger.")
    try:
        AllChem.ComputeGasteigerCharges(mol, nIter=12)
        charges = []
        for a in mol.GetAtoms():
            try:
                charges.append(float(a.GetDoubleProp("_GasteigerCharge")))
            except Exception:
                charges.append(0.0)
        return charges, "GASTEIGER"
    except Exception:
        return [0.0] * n, "NO_CHARGES"


def write_mol2_block(mol, title: str, charges: str = "gasteiger") -> str:
    """Render an RDKit molecule (with explicit H) as a TRIPOS MOL2 block."""
    if mol is None or mol.GetNumAtoms() == 0:
        raise LigandXError("cannot write MOL2 for an empty molecule")
    if mol.GetNumConformers() == 0:
        raise LigandXError(
            "cannot write MOL2: the molecule has no 3D coordinates "
            "(run the optimize stage first)"
        )
    mol = Chem.Mol(mol)  # copy so charge props do not leak

    conformer = mol.GetConformer()
    atom_types: Dict[int, str] = {}
    name_counters: Dict[str, int] = {}
    atom_lines: List[str] = []
    charges_list, charge_type = _compute_charges(mol, charges)

    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        atom_types[idx] = sybyl_atom_type(atom)
        el = atom.GetSymbol()
        name_counters[el] = name_counters.get(el, 0) + 1
        atom_name = f"{el}{name_counters[el]}"
        pos = conformer.GetAtomPosition(idx)
        atom_lines.append(
            f"{idx + 1:>7} {atom_name:<8} {pos.x:>10.4f} {pos.y:>10.4f} {pos.z:>10.4f} "
            f"{atom_types[idx]:<6} {1:>4} {'LIG1':<8} {charges_list[idx]:>10.4f}"
        )

    bond_lines: List[str] = []
    for i, bond in enumerate(mol.GetBonds(), 1):
        btype = _sybyl_bond_type(bond, atom_types)
        bond_lines.append(
            f"{i:>6} {bond.GetBeginAtomIdx() + 1:>5} {bond.GetEndAtomIdx() + 1:>5} {btype:>2}"
        )

    n_atoms, n_bonds = mol.GetNumAtoms(), mol.GetNumBonds()
    lines = [
        "#",
        f"#    Name: {title}",
        "#    Created by LigandX (built-in SYBYL MOL2 writer)",
        "#",
        "@<TRIPOS>MOLECULE",
        title,
        f"{n_atoms:>5}{n_bonds:>6}    1    0    0",
        "SMALL",
        charge_type,
        "",
        "",
        "@<TRIPOS>ATOM",
        *atom_lines,
        "@<TRIPOS>BOND",
        *bond_lines,
        "@<TRIPOS>SUBSTRUCTURE",
        f"{1:>6} {'LIG1':<9} {1:>4} {'TEMP':<6} {0:>14} {'****':<6} {'****':<6} {0:>4} {'ROOT':<4}",
        "",
    ]
    return "\n".join(lines)


# ===========================================================================
# PDBQT writers
# ===========================================================================


def _ad4_atom_type(atom) -> str:
    """Simplified AutoDock4 atom typing used by the built-in PDBQT writer."""
    el = atom.GetSymbol()
    if el == "C":
        return "A" if atom.GetIsAromatic() else "C"
    if el == "N":
        has_h = any(nb.GetSymbol() == "H" for nb in atom.GetNeighbors())
        # NA = H-bond acceptor nitrogen: aromatic or sp/sp2 N *without* an H.
        # (pyrrole N is aromatic but carries H -> plain N, not an acceptor)
        if (atom.GetIsAromatic() or atom.GetHybridization() in (SP, SP2)) and not has_h:
            return "NA"
        return "N"
    if el == "O":
        return "OA"
    if el == "S":
        return "SA"
    if el == "P":
        return "P"
    if el in ("F", "Cl", "Br", "I"):
        return {"Cl": "Cl", "Br": "Br"}.get(el, el)
    if el == "H":
        heavy_nb = next((nb for nb in atom.GetNeighbors() if nb.GetSymbol() != "H"), None)
        if heavy_nb is not None and heavy_nb.GetSymbol() in ("N", "O", "S"):
            return "HD"
        return "H"
    return el


def write_pdbqt_builtin(mol, title: str) -> Tuple[str, bool]:
    """Rigid PDBQT (AutoDock Vina format) with Gasteiger charges.

    Non-polar hydrogens are merged into their parent carbon; polar hydrogens
    are kept as HD. No torsion tree is generated (rigid body): for flexible
    docking install meeko or Open Babel and select those backends.
    Returns (pdbqt_text, is_flexible=False).
    """
    if mol is None or mol.GetNumAtoms() == 0:
        raise LigandXError("cannot write PDBQT for an empty molecule")
    if mol.GetNumConformers() == 0:
        raise LigandXError(
            "cannot write PDBQT: the molecule has no 3D coordinates "
            "(run the optimize stage first)"
        )
    mol = Chem.Mol(mol)
    try:
        AllChem.ComputeGasteigerCharges(mol, nIter=12)
    except Exception:
        pass
    conf = mol.GetConformer()

    # Merge non-polar hydrogens (bonded to carbon).
    merged: Dict[int, List[float]] = {}
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "H":
            continue
        parent = next((nb for nb in atom.GetNeighbors() if nb.GetSymbol() != "H"), None)
        if parent is not None and parent.GetSymbol() == "C":
            try:
                q = float(atom.GetDoubleProp("_GasteigerCharge"))
            except Exception:
                q = 0.0
            merged.setdefault(parent.GetIdx(), []).append(q)

    kept_lines: List[str] = []
    serial = 0
    counters: Dict[str, int] = {}
    lines: List[str] = [
        "REMARK  created by LigandX built-in PDBQT writer",
        f"REMARK  Name = {title}",
        "REMARK  rigid body (no torsion tree): install meeko/openbabel for flexible docking",
        "ROOT",
    ]
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        if atom.GetSymbol() == "H":
            parent = next((nb for nb in atom.GetNeighbors() if nb.GetSymbol() != "H"), None)
            if parent is not None and parent.GetSymbol() == "C":
                continue  # merged non-polar hydrogen
        serial += 1
        el = atom.GetSymbol()
        counters[el] = counters.get(el, 0) + 1
        atom_name = f"{el}{counters[el]}"
        try:
            q = float(atom.GetDoubleProp("_GasteigerCharge"))
        except Exception:
            q = 0.0
        q += sum(merged.get(idx, []))
        pos = conf.GetAtomPosition(idx)
        atype = _ad4_atom_type(atom)
        lines.append(
            f"ATOM  {serial:>5}  {atom_name:<3} LIG A   1    "
            f"{pos.x:>8.3f}{pos.y:>8.3f}{pos.z:>8.3f}  1.00  0.00    "
            f"{q:+.3f} {atype:<2}"
        )
        kept_lines.append(atype)
    lines.append("ENDROOT")
    lines.append("TORSDOF 0")
    return "\n".join(lines) + "\n", False


def write_pdbqt_meeko(mol, title: str) -> Tuple[str, bool]:
    """Full-featured flexible PDBQT through Meeko (recommended for Vina)."""
    if not MEEKO_OK:
        raise LigandXError("meeko is not installed (pip install meeko gemmi).")
    try:
        prep = MoleculePreparation()
        setups = prep(mol)
        if not setups:
            raise LigandXError("meeko produced no ligand setup")
        pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not ok:
            raise LigandXError(f"meeko failed: {err}")
    except LigandXError:
        raise
    except Exception as exc:
        raise LigandXError(f"meeko failed: {exc}") from exc
    header = f"REMARK  Name = {title}\nREMARK  generated by LigandX through meeko\n"
    return header + pdbqt, True


def obabel_run(in_path: Path, out_path: Path, extra_args: List[str]) -> Tuple[bool, str]:
    """Run the obabel executable; returns (ok, combined stderr/stdout text)."""
    binary = obabel_binary()
    cmd = [binary, str(in_path), "-O", str(out_path)] + extra_args
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        return False, "open babel timed out"
    text = ((proc.stdout or "") + (proc.stderr or "")).strip()
    if proc.returncode != 0:
        return False, text or f"obabel exited with code {proc.returncode}"
    if not out_path.exists() or out_path.stat().st_size == 0:
        return False, text or "obabel produced no output"
    return True, text


# ===========================================================================
# Structure loading helpers (RDKit)
# ===========================================================================


def load_structure(path: Path):
    """Load a structure file with RDKit. Returns (mol, format) or raises."""
    if not RDKIT_OK:
        raise LigandXError("RDKit is required (pip install rdkit).")
    suffix = path.suffix.lower()
    if suffix in (".sdf", ".sd"):
        supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=False)
        mol = next(iter(supplier), None)
    elif suffix == ".mol":
        mol = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=False)
    elif suffix == ".mol2":
        mol = Chem.MolFromMol2File(str(path), removeHs=False, sanitize=False)
    elif suffix == ".pdb":
        mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=False)
    elif suffix in (".smi", ".smiles"):
        text = path.read_text(encoding="utf-8", errors="replace").strip().splitlines()
        if not text:
            raise LigandXError("empty SMILES file")
        smiles = text[0].split()[0]
        name = sanitize_filename(" ".join(text[0].split()[1:])) or path.stem
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise LigandXError(f"invalid SMILES: {smiles}")
        mol.SetProp("_Name", name)
        return mol, "smi"
    else:
        raise LigandXError(f"unsupported structure format: {path.suffix}")
    if mol is None:
        raise LigandXError("could not parse structure file")
    mol.SetProp("_Name", mol.GetProp("_Name") if mol.HasProp("_Name") and mol.GetProp("_Name") else path.stem)
    return mol, "mol"


def _sanitize_mol(mol):
    """Sanitize a molecule loaded with sanitize=False (best effort)."""
    try:
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            mol,
            Chem.SanitizeFlags.SANITIZE_ALL
            | Chem.SanitizeFlags.SANITIZE_KEKULIZE
            | Chem.SanitizeFlags.SANITIZE_SETAROMATICITY,
        )
        Chem.AssignStereochemistryFrom3D(mol)
        return mol, None
    except Exception as exc:
        try:
            # retry without kekulization/aromaticity perception
            mol2 = Chem.Mol(mol)
            mol2.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(mol2, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE)
            return mol2, f"sanitized leniently ({exc.__class__.__name__})"
        except Exception as exc2:
            raise LigandXError(f"could not sanitize molecule: {exc2}") from exc2


# ===========================================================================
# Optimization (step 2)
# ===========================================================================


def _embed_3d(mol, seed: int, conformers: int):
    """ETKDGv3 embedding. Returns (mol, n_conformers, note)."""
    params = rdDistGeom.ETKDGv3()
    params.randomSeed = seed
    if conformers > 1:
        params.pruneRmsThresh = 0.5
    try:
        if conformers > 1:
            cids = list(rdDistGeom.EmbedMultipleConfs(mol, numConfs=conformers, params=params))
        else:
            code = rdDistGeom.EmbedMolecule(mol, params)
            cids = [code] if code == 0 else []
    except Exception:
        cids = []
    if not cids:
        params = rdDistGeom.ETKDGv3()
        params.randomSeed = seed
        params.useRandomCoords = True
        try:
            if conformers > 1:
                cids = list(rdDistGeom.EmbedMultipleConfs(mol, numConfs=conformers, params=params))
            else:
                code = rdDistGeom.EmbedMolecule(mol, params)
                cids = [code] if code == 0 else []
        except Exception:
            cids = []
    if not cids:
        raise LigandXError("3D coordinate generation (ETKDG) failed")
    return mol, len(cids), ""


def _optimize_rdkit_ff(mol, force_field: str, max_iters: int):
    """Optimize all conformers with one RDKit force field.

    Returns (energy, converged, ff_used, best_conf_id); raises ValueError when
    the molecule is not parameterized for the requested force field.
    """
    if force_field in ("mmff94s", "mmff94"):
        if not AllChem.MMFFHasAllMoleculeParams(mol):
            raise ValueError(f"MMFF params unavailable for variant {force_field}")
        results = AllChem.MMFFOptimizeMoleculeConfs(
            mol, numThreads=1, mmffVariant=_MMFF_VARIANTS[force_field], maxIters=max_iters
        )
    else:  # uff
        if not AllChem.UFFHasAllMoleculeParams(mol):
            raise ValueError("UFF params unavailable")
        results = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=max_iters)
    # results: list of (not_converged, energy) per conformer; lowest energy wins.
    conf_ids = [c.GetId() for c in mol.GetConformers()]
    best_energy, best_conf, best_not_conv = None, None, None
    for cid, res in zip(conf_ids, results):
        energy = float(res[1])
        if best_energy is None or energy < best_energy:
            best_energy, best_conf, best_not_conv = energy, cid, res[0]
    return best_energy, best_not_conv == 0, force_field, best_conf


def _keep_only_conformer(mol, conf_id: int) -> None:
    """Drop every conformer except the chosen (lowest-energy) one."""
    for cid in [c.GetId() for c in mol.GetConformers()]:
        if cid != conf_id:
            mol.RemoveConformer(cid)
    if mol.GetNumConformers():
        mol.GetConformer().SetId(0)


def optimize_with_rdkit(
    in_path: Path,
    out_path: Path,
    force_field: str,
    strategy: str,
    conformers: int,
    max_iters: int,
    add_h: bool,
    reembed: bool,
    seed: int,
    query_id: str = "",
) -> MoleculeResult:
    """Load one structure, embed/optimize with RDKit and write the optimized SDF."""
    stem = in_path.stem
    result = MoleculeResult(name=stem, query_id=query_id, stage="optimize", engine="rdkit")
    mol, fmt = load_structure(in_path)
    mol, sanitize_note = _sanitize_mol(mol)
    if sanitize_note:
        result.notes.append(sanitize_note)

    has_confs = mol.GetNumConformers() > 0
    has_3d = False
    if has_confs:
        pos = mol.GetConformer().GetPositions()
        has_3d = bool(pos.std() > 1e-3) if len(pos) else False

    if add_h:
        mol = Chem.AddHs(mol, addCoords=has_3d)

    need_embed = reembed or not has_3d or conformers > 1
    if need_embed:
        mol, n_conf, note = _embed_3d(mol, seed, conformers)
        result.conformers = n_conf
        if reembed and has_3d:
            result.notes.append("3D coordinates regenerated (re-embed requested)")
        elif not has_3d:
            result.notes.append("3D coordinates generated with ETKDGv3")
    else:
        result.conformers = 1

    # Force field chain: selected ff first, then automatic fallback.
    if strategy == "auto":
        chain = [force_field] + [f for f in ("mmff94s", "mmff94", "uff") if f != force_field]
    else:
        chain = [force_field]
    energy = None
    converged = ""
    ff_used = force_field
    last_error = None
    for ff in chain:
        try:
            energy, ok, ff_used, best_conf = _optimize_rdkit_ff(mol, ff, max_iters)
            converged = "yes" if ok else "no (max iters)"
            if ff != force_field:
                result.notes.append(f"fallback force field used: {ff}")
            _keep_only_conformer(mol, best_conf)
            break
        except ValueError as exc:
            last_error = str(exc)
            continue
    if energy is None:
        raise LigandXError(
            f"force field optimization failed: {last_error or 'no compatible force field'}"
        )

    result.force_field = ff_used
    result.energy = energy
    result.converged = converged
    result.dimension = 3

    mol.SetProp("_Name", stem)
    mol.SetProp("ligandx_engine", "rdkit")
    mol.SetProp("ligandx_force_field", ff_used)
    mol.SetProp("ligandx_energy_kcal_mol", f"{energy:.4f}")
    mol.SetProp("ligandx_converged", converged)
    mol.SetProp("ligandx_conformers", str(result.conformers))
    mol.SetProp("ligandx_dimension", "3")
    if query_id:
        mol.SetProp("ligandx_query_id", query_id)
    for i, note in enumerate(result.notes):
        mol.SetProp(f"ligandx_note_{i}", note)
    writer = Chem.SDWriter(str(out_path))
    writer.write(mol)
    writer.close()
    result.outputs = {"sdf": str(out_path)}
    return result


def optimize_with_openbabel(
    in_path: Path,
    out_path: Path,
    force_field: str,
    strategy: str,
    max_iters: int,
    conformers: int,
    query_id: str = "",
) -> MoleculeResult:
    """Optimize one structure with the Open Babel executable."""
    stem = in_path.stem
    result = MoleculeResult(name=stem, query_id=query_id, stage="optimize", engine="openbabel")
    if conformers > 1:
        c_warn("multi-conformer generation is only available with the RDKit engine; using 1 conformer for Open Babel")
        result.notes.append("conformer sampling skipped (not supported by Open Babel engine)")
        result.conformers = 1

    # Does the input already have 3D coordinates?
    needs_gen3d = True
    try:
        mol, _ = load_structure(in_path)
        if mol is not None and mol.GetNumConformers() > 0:
            pos = mol.GetConformer().GetPositions()
            if len(pos) and pos.std() > 1e-3:
                needs_gen3d = False
    except Exception:
        pass

    args: List[str] = []
    if needs_gen3d:
        args.append("--gen3d")
    args += ["--minimize", "--ff", OBABEL_FF_NAMES[force_field], "--steps", str(max_iters), "--sd"]

    ok, text = obabel_run(in_path, out_path, args)
    if not ok and strategy == "auto" and force_field != "uff":
        result.notes.append(f"{force_field} failed with Open Babel; retrying with UFF")
        force_field = "uff"
        args = (["--gen3d"] if needs_gen3d else []) + [
            "--minimize", "--ff", "UFF", "--steps", str(max_iters), "--sd"
        ]
        ok, text = obabel_run(in_path, out_path, args)
    if not ok:
        raise LigandXError(f"Open Babel optimization failed: {text[:200]}")

    # Re-read result to store properties in a standardized SDF.
    energy = None
    try:
        supplier = Chem.SDMolSupplier(str(out_path), removeHs=False, sanitize=False)
        mol = next(iter(supplier), None)
        if mol is not None and mol.HasProp("Energy"):
            energy = float(mol.GetProp("Energy"))
    except Exception:
        mol = None
    if mol is not None:
        try:
            mol.UpdatePropertyCache(strict=False)
        except Exception:
            pass
        mol.SetProp("_Name", stem)
        mol.SetProp("ligandx_engine", "openbabel")
        mol.SetProp("ligandx_force_field", force_field)
        mol.SetProp("ligandx_dimension", "3")
        if energy is not None:
            mol.SetProp("ligandx_energy_kcal_mol", f"{energy:.4f}")
        if query_id:
            mol.SetProp("ligandx_query_id", query_id)
        writer = Chem.SDWriter(str(out_path))
        writer.write(mol)
        writer.close()

    result.force_field = force_field
    result.energy = energy
    result.dimension = 3
    result.converged = ""  # obabel does not report convergence flags
    result.outputs = {"sdf": str(out_path)}
    return result


def _optimize_worker(payload: Dict[str, Any]) -> MoleculeResult:
    """Process-pool worker for the optimize stage (top-level: picklable)."""
    in_path = Path(payload["in_path"])
    out_path = Path(payload["out_path"])
    try:
        if payload["engine"] == "openbabel":
            return optimize_with_openbabel(
                in_path,
                out_path,
                payload["force_field"],
                payload["strategy"],
                payload["max_iters"],
                payload["conformers"],
                payload["query_id"],
            )
        return optimize_with_rdkit(
            in_path,
            out_path,
            payload["force_field"],
            payload["strategy"],
            payload["conformers"],
            payload["max_iters"],
            payload["add_h"],
            payload["reembed"],
            payload["seed"],
            payload["query_id"],
        )
    except Exception as exc:
        res = MoleculeResult(
            name=in_path.stem, query_id=payload.get("query_id", ""),
            stage="optimize", status="error",
            engine=payload["engine"], message=f"{type(exc).__name__}: {exc}"[:400],
        )
        return res


# ===========================================================================
# Conversion (step 3)
# ===========================================================================


def _write_sdf(mol, path: Path, v3000: bool) -> None:
    writer = Chem.SDWriter(str(path))
    if v3000:
        writer.SetForceV3000(True)
    writer.write(mol)
    writer.close()


# Open Babel charge models for the --partialcharge flag (MOL2/PDBQT).
OBABEL_CHARGE_NAMES = {"gasteiger": "gasteiger", "mmff": "mmff94", "none": ""}


def _convert_one(mol, stem: str, fmt: str, out_dir: Path, engine: str,
                 pdbqt_backend: str, charges: str, v3000: bool) -> Tuple[str, List[str]]:
    """Convert one loaded molecule to `fmt`.

    Returns (output_file_path, notes): notes document every fallback so it
    reaches the summary CSV instead of being lost in the console.
    """
    notes: List[str] = []
    ensure_dir(out_dir)
    out_path = out_dir / f"{stem}.{fmt}"

    if fmt == "mol2":
        if engine == "openbabel":
            args = ["-omol2", "-h"]
            charge_model = OBABEL_CHARGE_NAMES.get(charges, "gasteiger")
            if charge_model:
                args += ["--partialcharge", charge_model]
            ok, text = obabel_run(Path(mol.GetProp("_ligandx_source_file")), out_path, args)
            if not ok:
                raise LigandXError(f"Open Babel MOL2 conversion failed: {text[:200]}")
        else:
            text = write_mol2_block(mol, stem, charges=charges)
            safe_write_text(out_path, text)
        return str(out_path), notes

    if fmt == "pdbqt":
        backend = pdbqt_backend
        if backend == "auto":
            if MEEKO_OK:
                backend = "meeko"
            elif detect_engines()["openbabel"]["available"]:
                backend = "openbabel"
            else:
                backend = "builtin"
        flexible = False
        if backend == "meeko":
            try:
                text, flexible = write_pdbqt_meeko(mol, stem)
            except Exception as exc:
                c_info(f"meeko failed ({exc}); falling back to the built-in writer")
                notes.append(f"meeko failed ({exc}); rigid built-in PDBQT written")
                text, flexible = write_pdbqt_builtin(mol, stem)
        elif backend == "openbabel":
            args = ["-opdbqt", "-h"]
            charge_model = OBABEL_CHARGE_NAMES.get(charges, "gasteiger")
            if charge_model:
                args += ["--partialcharge", charge_model]
            ok, text = obabel_run(
                Path(mol.GetProp("_ligandx_source_file")), out_path, args
            )
            if not ok:
                notes.append("Open Babel PDBQT failed; rigid built-in PDBQT written")
                text, flexible = write_pdbqt_builtin(mol, stem)
                safe_write_text(out_path, text)
            else:
                return str(out_path), notes
        else:
            text, flexible = write_pdbqt_builtin(mol, stem)
        safe_write_text(out_path, text)
        _ = flexible
        return str(out_path), notes

    if fmt == "sdf":
        _write_sdf(mol, out_path, v3000)
        return str(out_path), notes

    if fmt == "pdb":
        block = Chem.MolToPDBBlock(mol)
        safe_write_text(out_path, block)
        return str(out_path), notes

    if fmt == "mol":
        block = Chem.MolToMolBlock(mol, kekulize=True, forceV3000=v3000)
        safe_write_text(out_path, block)
        return str(out_path), notes

    raise LigandXError(f"unsupported output format: {fmt}")


def _convert_worker(payload: Dict[str, Any]) -> MoleculeResult:
    """Process-pool worker for the convert stage (top-level: picklable)."""
    in_path = Path(payload["in_path"])
    out_dir = Path(payload["out_dir"])
    formats: List[str] = payload["formats"]
    stem = in_path.stem
    result = MoleculeResult(name=stem, stage="convert",
                            query_id=payload.get("query_id", ""))
    try:
        if not RDKIT_OK:
            raise LigandXError("RDKit is required (pip install rdkit).")
        supplier = Chem.SDMolSupplier(str(in_path), removeHs=False, sanitize=False)
        mol = next(iter(supplier), None)
        if mol is None:
            raise LigandXError("could not read optimized SDF")
        mol.UpdatePropertyCache(strict=False)
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            pass
        if mol.HasProp("_Name") and mol.GetProp("_Name").strip():
            stem = mol.GetProp("_Name")
        if mol.HasProp("ligandx_query_id"):
            result.query_id = mol.GetProp("ligandx_query_id")
        if mol.HasProp("ligandx_force_field"):
            result.force_field = mol.GetProp("ligandx_force_field")
        if mol.HasProp("ligandx_energy_kcal_mol"):
            try:
                result.energy = float(mol.GetProp("ligandx_energy_kcal_mol"))
            except ValueError:
                pass
        mol.SetProp("_ligandx_source_file", str(in_path))

        # Docking files must carry explicit hydrogens: H-bond donors (HD) and
        # meeko's torsion tree both need them. AddHs is a no-op when the SDF
        # already has explicit H (the optimize stage adds them by default);
        # molecules optimized with --no-hydrogens are repaired here instead of
        # silently producing files that cannot form H-bonds.
        n_h = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "H")
        if n_h == 0 and mol.GetNumConformers() > 0:
            mol = Chem.AddHs(mol, addCoords=True)
            result.notes.append("hydrogens added during conversion")

        per_format: bool = payload["per_format"]
        for fmt in formats:
            target_dir = out_dir / fmt if per_format else out_dir
            out_path, conv_notes = _convert_one(
                mol, stem, fmt, target_dir, payload["engine"],
                payload["pdbqt_backend"], payload["charges"], payload["v3000"],
            )
            result.outputs[fmt] = str(out_path)
            for note in conv_notes:
                if note not in result.notes:
                    result.notes.append(note)
        result.status = "ok"
    except Exception as exc:
        result.status = "error"
        result.message = f"{type(exc).__name__}: {exc}"[:400]
    return result


# ===========================================================================
# Run logger (detailed text log)
# ===========================================================================


class RunLogger:
    """Timestamped log file with all warnings, errors and stage details."""

    def __init__(self, base_dir: Path):
        base_dir = ensure_dir(base_dir)
        self.path = base_dir / f"ligandx_{timestamp_slug()}.log"
        self._fh = open(self.path, "a", encoding="utf-8")
        self.log("INFO", f"LigandX v{__version__} run started")

    def log(self, level: str, msg: str) -> None:
        stamp = _dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        for line in str(msg).splitlines() or [""]:
            self._fh.write(f"[{stamp}] {level:<5} {line}\n")
        self._fh.flush()

    def log_result(self, result: MoleculeResult) -> None:
        level = "INFO" if result.status == "ok" else "ERROR"
        extra = result.message or ""
        if result.notes:
            extra = (extra + " | " if extra else "") + "; ".join(result.notes)
        self.log(level, f"{result.stage or '?'} | {result.name} | {result.status.upper()} {extra}".rstrip())

    def close(self) -> None:
        try:
            self._fh.close()
        except Exception:
            pass


# ===========================================================================
# Stage state persistence (default paths between separate invocations)
# ===========================================================================

STATE_FILE = "ligandx_state.json"


def save_state(base_dir: Path, **data: Any) -> None:
    try:
        path = ensure_dir(base_dir) / STATE_FILE
        current: Dict[str, Any] = {}
        if path.exists():
            try:
                current = json.loads(path.read_text(encoding="utf-8"))
            except Exception:
                current = {}
        current.update(data)
        current["updated"] = _dt.datetime.now().isoformat(timespec="seconds")
        path.write_text(json.dumps(current, indent=2), encoding="utf-8")
    except Exception:
        pass


def load_state(base_dir: Path) -> Optional[Dict[str, Any]]:
    path = base_dir / STATE_FILE
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def default_state_base() -> Path:
    return Path.cwd() / "ligandx_output"


# ===========================================================================
# Stage configurations
# ===========================================================================


@dataclass
class FetchConfig:
    source: str
    dimension: str = "auto"
    workers: int = 4
    api_key: str = ""
    out_base: Path = Path("ligandx_output")
    folder: str = "1_fetched"


@dataclass
class OptimizeConfig:
    engine: str = "rdkit"
    force_field: str = "mmff94s"
    strategy: str = "auto"
    conformers: int = 1
    max_iters: int = 500
    add_h: bool = True
    reembed: bool = False
    seed: int = 42
    workers: int = 4
    out_base: Path = Path("ligandx_output")
    folder: str = "2_optimized"


@dataclass
class ConvertConfig:
    engine: str = "rdkit"
    formats: List[str] = field(default_factory=lambda: ["mol2", "pdbqt", "sdf", "pdb", "mol"])
    pdbqt_backend: str = "auto"
    charges: str = "gasteiger"
    per_format: bool = True
    v3000: bool = False
    overwrite: bool = False
    workers: int = 4
    out_base: Path = Path("ligandx_output")
    folder: str = "3_docking"


# ===========================================================================
# STAGE 1 - FETCH
# ===========================================================================


def _fetch_record_done(rec: CompoundRecord, fetch_dir: Path,
                       used_stems: Optional[Dict[str, int]] = None) -> MoleculeResult:
    """Write the fetched structure file and build the stage result.

    `used_stems` guarantees unique file names: repeated identifiers (or names
    that sanitize identically, e.g. two long SMILES truncated to 40 chars)
    would otherwise silently overwrite each other's file.
    """
    stem = rec.out_stem
    if used_stems is not None:
        if stem in used_stems:
            n = 2
            while f"{stem}_{n}" in used_stems:
                n += 1
            stem = f"{stem}_{n}"
            rec.notes = list(rec.notes) + [
                "duplicated output name; file suffixed to avoid overwriting"
            ]
        used_stems[stem] = 1
    result = MoleculeResult(
        name=stem,
        query_id=str(rec.query_id),
        stage="fetch",
        status="ok" if rec.status == "ok" else "error",
        source=rec.source,
        smiles=rec.smiles,
        structure_format=rec.structure_format,
        dimension=rec.dimension,
        message=rec.message,
        notes=list(rec.notes),
        props={k: rec.properties.get(k, "") for k in PROP_KEYS},
    )
    if rec.status == "ok":
        ext = {"sdf": "sdf", "mol": "mol", "smi": "smi"}[rec.structure_format]
        path = fetch_dir / f"{stem}.{ext}"  # `stem`, not rec.out_stem: keep it unique
        if ext == "smi":
            text = rec.smiles
            if rec.name and sanitize_filename(rec.name).lower() != rec.smiles.lower():
                text += f" {sanitize_filename(rec.name)}"
            safe_write_text(path, text)
        else:
            safe_write_text(path, rec.structure_text)
        result.outputs = {ext: str(path)}
        result.props["structure_file"] = str(path)
    return result


def _fetch_progress_line(idx: int, total: int, result: MoleculeResult) -> None:
    if result.status == "ok":
        p = result.props
        bits = []
        if p.get("source_id"):
            bits.append(str(p["source_id"]))
        if result.structure_format:
            bits.append(f"{result.structure_format.upper()} {result.dimension}D" if result.dimension else result.structure_format.upper())
        if p.get("formula"):
            bits.append(str(p["formula"]))
        if p.get("molecular_weight"):
            bits.append(f"MW {p['molecular_weight']}")
        c_progress(idx, total, result.name, "OK", " | ".join(bits))
    else:
        c_progress(idx, total, result.name, "FAIL", result.message[:70])


def stage_fetch(records: List[CompoundRecord], cfg: FetchConfig, logger: RunLogger) -> Tuple[List[MoleculeResult], Path]:
    fetch_dir = ensure_dir(cfg.out_base / cfg.folder)
    total = len(records)
    c_step(
        "STEP 1/3",
        f"FETCH: downloading structures for {total} ligand(s)",
        [
            f"Source: {SOURCES[cfg.source]['label']}",
            f"Output folder: {fetch_dir}",
            f"Parallel workers: {cfg.workers}",
            f"Preferred structure dimension: {cfg.dimension}",
        ],
    )
    logger.log("INFO", f"fetch stage: {total} molecules from {cfg.source}")

    results: List[MoleculeResult] = []
    used_stems: Dict[str, int] = {}

    if cfg.source == "smiles":
        for i, rec in enumerate(records, 1):
            rec = fetch_local_smiles(rec)
            result = _fetch_record_done(rec, fetch_dir, used_stems)
            results.append(result)
            _fetch_progress_line(i, total, result)
            logger.log_result(result)
    else:
        with ThreadPoolExecutor(max_workers=cfg.workers) as pool:
            future_map = {
                pool.submit(run_fetcher, cfg.source, rec, cfg.dimension, cfg.api_key): rec
                for rec in records
            }
            for i, future in enumerate(as_completed(future_map), 1):
                rec = future_map[future]
                try:
                    rec = future.result()
                except LigandXError as exc:
                    rec.status = "error"
                    rec.message = str(exc)[:250]
                except Exception as exc:  # defensive: never kill the batch
                    rec.status = "error"
                    rec.message = f"{type(exc).__name__}: {exc}"[:250]
                result = _fetch_record_done(rec, fetch_dir, used_stems)
                results.append(result)
                _fetch_progress_line(i, total, result)
                logger.log_result(result)

    # Keep the input order in the report.
    order = {str(r.query_id): i for i, r in enumerate(records)}
    results.sort(key=lambda r: order.get(r.query_id, 10 ** 9))

    n_ok = sum(1 for r in results if r.status == "ok")
    c_info(f"Fetch finished: {human_count(n_ok, total - n_ok)}. Files in: {fetch_dir}")

    # Properties table with everything obtained from the remote source.
    props_path = fetch_dir.parent / "fetched_properties.csv"
    try:
        _write_fetched_properties(results, props_path)
        c_info(f"Downloaded properties table: {props_path}")
    except Exception as exc:
        c_warn(f"Could not write the properties table: {exc}")
    logger.log("INFO", f"fetch summary: {n_ok} ok, {total - n_ok} failed")

    return results, fetch_dir


def _write_fetched_properties(results: List[MoleculeResult], path: Path) -> None:
    columns = (
        "molecule", "query_id", "source", *PROP_KEYS,
        "structure_format", "dimension", "structure_file", "status", "message",
    )
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(columns)
        for r in results:
            row = [r.name, r.query_id, r.source]
            row += [r.props.get(k, "") for k in PROP_KEYS]
            row += [
                r.structure_format,
                r.dimension,
                r.props.get("structure_file", ""),
                r.status,
                r.message,
            ]
            writer.writerow(row)


# ===========================================================================
# STAGE 2 - OPTIMIZE
# ===========================================================================

OPTIMIZE_INPUT_EXTENSIONS = {".sdf", ".sd", ".mol", ".mol2", ".smi", ".smiles"}


def list_optimize_inputs(input_dir: Path) -> List[Path]:
    files = [
        p for p in sorted(input_dir.rglob("*"))
        if p.is_file() and p.suffix.lower() in OPTIMIZE_INPUT_EXTENSIONS
    ]
    if not files:
        raise LigandXError(
            f"No structure files found in {input_dir} "
            f"(supported: {', '.join(sorted(OPTIMIZE_INPUT_EXTENSIONS))})"
        )
    return files


def stage_optimize(input_dir: Path, cfg: OptimizeConfig, logger: RunLogger) -> Tuple[List[MoleculeResult], Path]:
    files = list_optimize_inputs(input_dir)
    out_dir = ensure_dir(cfg.out_base / cfg.folder)
    total = len(files)
    engine_name = "RDKit" if cfg.engine == "rdkit" else "Open Babel"
    details = [
        f"Engine: {engine_name}",
        f"Force field: {cfg.force_field.upper()} (strategy: {cfg.strategy})",
        f"Conformers: {cfg.conformers} | Max iterations: {cfg.max_iters} | Seed: {cfg.seed}",
        f"Add hydrogens: {'yes' if cfg.add_h else 'no'} | Re-embed existing 3D: {'yes' if cfg.reembed else 'no'}",
        f"Input folder: {input_dir}",
        f"Output folder: {out_dir}",
        f"Parallel workers: {cfg.workers}",
    ]
    c_step("STEP 2/3", f"OPTIMIZE: geometry optimization of {total} ligand(s)", details)
    logger.log("INFO", f"optimize stage: {total} files, engine={cfg.engine}, ff={cfg.force_field}")

    payloads = [
        {
            "in_path": str(f),
            "out_path": str(out_dir / f"{f.stem}.sdf"),
            "engine": cfg.engine,
            "force_field": cfg.force_field,
            "strategy": cfg.strategy,
            "conformers": cfg.conformers,
            "max_iters": cfg.max_iters,
            "add_h": cfg.add_h,
            "reembed": cfg.reembed,
            "seed": cfg.seed,
            "query_id": f.stem.split("__")[-1],
        }
        for f in files
    ]

    results: List[MoleculeResult] = []

    def _collect(idx: int, result: MoleculeResult) -> None:
        results.append(result)
        if result.status == "ok":
            extra = ""
            if result.energy is not None:
                extra = f"E = {result.energy:.2f} kcal/mol ({result.force_field}, {result.converged})"
            nconf = f" | best of {result.conformers}" if result.conformers > 1 else ""
            c_progress(idx, total, result.name, "OK", f"{extra}{nconf}")
        else:
            c_progress(idx, total, result.name, "FAIL", result.message[:70])
        logger.log_result(result)

    if cfg.workers <= 1:
        for i, payload in enumerate(payloads, 1):
            _collect(i, _optimize_worker(payload))
    else:
        with ProcessPoolExecutor(max_workers=cfg.workers) as pool:
            future_map = {pool.submit(_optimize_worker, p): p for p in payloads}
            for i, future in enumerate(as_completed(future_map), 1):
                payload = future_map[future]  # attribute errors to the right molecule
                try:
                    _collect(i, future.result())
                except Exception as exc:
                    res = MoleculeResult(
                        name=Path(payload["in_path"]).stem,
                        stage="optimize", status="error",
                        engine=cfg.engine,
                        message=f"{type(exc).__name__}: {exc}"[:250],
                    )
                    _collect(i, res)

    n_ok = sum(1 for r in results if r.status == "ok")
    c_info(f"Optimization finished: {human_count(n_ok, total - n_ok)}. Files in: {out_dir}")
    logger.log("INFO", f"optimize summary: {n_ok} ok, {total - n_ok} failed")
    return results, out_dir


# ===========================================================================
# STAGE 3 - CONVERT
# ===========================================================================


def stage_convert(input_dir: Path, cfg: ConvertConfig, logger: RunLogger) -> Tuple[List[MoleculeResult], Path]:
    files = [
        p for p in sorted(input_dir.rglob("*"))
        if p.is_file() and p.suffix.lower() in {".sdf", ".sd"}
    ]
    if not files:
        raise LigandXError(f"No optimized SDF files found in {input_dir}")
    out_dir = ensure_dir(cfg.out_base / cfg.folder)
    total = len(files)

    backend = cfg.pdbqt_backend
    if "pdbqt" in cfg.formats and backend == "auto":
        if MEEKO_OK:
            backend = "meeko"
        elif detect_engines()["openbabel"]["available"]:
            backend = "openbabel"
        else:
            backend = "builtin"
    engine_name = "RDKit (built-in writers)" if cfg.engine == "rdkit" else "Open Babel"
    details = [
        f"Engine: {engine_name}",
        f"Formats: {', '.join(cfg.formats)}",
        ("Output layout: one subfolder per format" if cfg.per_format
         else f"Output layout: single folder ({out_dir})"),
        f"Partial charges (MOL2): {cfg.charges}",
    ]
    if "pdbqt" in cfg.formats:
        details.append(f"PDBQT backend: {backend}")
    details += [f"Input folder: {input_dir}", f"Output folder: {out_dir}", f"Parallel workers: {cfg.workers}"]
    c_step("STEP 3/3", f"CONVERT: generating docking files for {total} ligand(s)", details)
    logger.log(
        "INFO",
        f"convert stage: {total} files, formats={cfg.formats}, engine={cfg.engine}, pdbqt={backend}",
    )

    if cfg.per_format:
        for fmt in cfg.formats:
            ensure_dir(out_dir / fmt)

    results: List[MoleculeResult] = []
    payloads: List[Optional[Dict[str, Any]]] = []
    for f in files:
        stem = f.stem
        targets = [out_dir / fmt / f"{stem}.{fmt}" if cfg.per_format else out_dir / f"{stem}.{fmt}" for fmt in cfg.formats]
        if not cfg.overwrite and all(t.exists() for t in targets):
            results.append(
                MoleculeResult(
                    name=stem, stage="convert", status="ok",
                    outputs={fmt: str(t) for fmt, t in zip(cfg.formats, targets)},
                    message="outputs already existed (use --overwrite to regenerate)",
                )
            )
            payloads.append(None)
        else:
            payloads.append(
                {
                    "in_path": str(f),
                    "out_dir": str(out_dir),
                    "formats": list(cfg.formats),
                    "engine": cfg.engine,
                    "pdbqt_backend": cfg.pdbqt_backend,
                    "charges": cfg.charges,
                    "per_format": cfg.per_format,
                    "v3000": cfg.v3000,
                }
            )

    # order: existing files first (already added), then workers
    worker_results: List[MoleculeResult] = []
    if cfg.workers <= 1:
        for payload in payloads:
            if payload is not None:
                worker_results.append(_convert_worker(payload))
    else:
        active = [p for p in payloads if p is not None]
        if active:
            with ProcessPoolExecutor(max_workers=cfg.workers) as pool:
                futures = [pool.submit(_convert_worker, p) for p in active]
                for future in as_completed(futures):
                    try:
                        worker_results.append(future.result())
                    except Exception as exc:
                        worker_results.append(
                            MoleculeResult(
                                name="?", stage="convert", status="error",
                                message=f"{type(exc).__name__}: {exc}"[:250],
                            )
                        )

    results.extend(worker_results)
    results.sort(key=lambda r: r.name)

    for i, result in enumerate(results, 1):
        if result.status == "ok":
            extra = ", ".join(result.outputs.keys())
            if result.message:
                extra = f"{result.message[:60]}"
            c_progress(i, total, result.name, "OK", extra)
        else:
            c_progress(i, total, result.name, "FAIL", result.message[:70])
        logger.log_result(result)

    n_ok = sum(1 for r in results if r.status == "ok")
    c_info(f"Conversion finished: {human_count(n_ok, total - n_ok)}. Files in: {out_dir}")
    if cfg.per_format:
        for fmt in cfg.formats:
            count = len(list((out_dir / fmt).glob(f"*.{fmt}"))) if (out_dir / fmt).is_dir() else 0
            c_info(f"  {fmt.upper():<6} {count:>4} file(s): {out_dir / fmt}")
    logger.log("INFO", f"convert summary: {n_ok} ok, {total - n_ok} failed")
    return results, out_dir


# ===========================================================================
# Reports (summary CSV + terminal table)
# ===========================================================================

_SUMMARY_COLUMNS = (
    "molecule", "query_id", "source", "source_id", "status", "canonical_smiles",
    "formula", "molecular_weight", "xlogp", "tpsa", "hbd", "hba", "rotatable_bonds",
    "inchikey", "structure_format", "dimension", "engine", "force_field",
    "energy_kcal_mol", "converged", "conformers", "formats", "files", "message",
)


def combine_results(result_lists: Sequence[List[MoleculeResult]]) -> List[MoleculeResult]:
    """Merge results of several stages by molecule name (used by `run`)."""
    merged: Dict[str, MoleculeResult] = {}
    for lst in result_lists:
        for r in lst:
            m = merged.setdefault(r.name, MoleculeResult(name=r.name))
            if r.query_id and not m.query_id:
                m.query_id = r.query_id
            if r.source and not m.source:
                m.source = r.source
            if r.stage:
                m.stage = r.stage
            if r.structure_format and not m.structure_format:
                m.structure_format = r.structure_format
            if r.dimension and not m.dimension:
                m.dimension = r.dimension
            if r.engine and not m.engine:
                m.engine = r.engine
            if r.force_field and not m.force_field:
                m.force_field = r.force_field
            if r.energy is not None and m.energy is None:
                m.energy, m.converged, m.conformers = r.energy, r.converged, r.conformers
            m.outputs.update(r.outputs)
            m.props.update(r.props)
            m.notes.extend(n for n in r.notes if n not in m.notes)
            if r.status == "error":
                m.status = "error"
                m.message = "; ".join(x for x in (m.message, r.message) if x)
    return list(merged.values())


def write_summary_csv(results: List[MoleculeResult], path: Path) -> Path:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(_SUMMARY_COLUMNS)
        for r in results:
            p = r.props
            # Fallback notes (force-field switches, added hydrogens, meeko
            # fallbacks, ...) belong in the report, not only in the console.
            message = "; ".join(x for x in [r.message, *r.notes] if x)
            writer.writerow(
                [
                    r.name,
                    r.query_id,
                    r.source,
                    p.get("source_id", ""),
                    r.status,
                    p.get("canonical_smiles", r.smiles or ""),
                    p.get("formula", ""),
                    p.get("molecular_weight", ""),
                    p.get("xlogp", ""),
                    p.get("tpsa", ""),
                    p.get("hbd", ""),
                    p.get("hba", ""),
                    p.get("rotatable_bonds", ""),
                    p.get("inchikey", ""),
                    r.structure_format,
                    r.dimension,
                    r.engine,
                    r.force_field,
                    r.energy_str(),
                    r.converged,
                    r.conformers,
                    ",".join(r.outputs.keys()),
                    ";".join(r.outputs.values()),
                    message,
                ]
            )
    return path


def print_summary_table(results: List[MoleculeResult], stage: str) -> None:
    n_ok = sum(1 for r in results if r.status == "ok")
    n_fail = len(results) - n_ok
    print(f"\n{_C.BOLD}SUMMARY ({stage}){_C.RESET}  {human_count(n_ok, n_fail)}", flush=True)
    header = f"  {'molecule':<34.34} {'status':<7} {'E (kcal/mol)':>13}  {'force field':<10} formats"
    print(header, flush=True)
    print("  " + "-" * (len(header) - 2), flush=True)
    for r in results:
        energy = f"{r.energy:13.2f}" if r.energy is not None else " " * 13
        status = "OK" if r.status == "ok" else "FAIL"
        col = _C.GREEN if r.status == "ok" else _C.RED
        print(
            f"  {r.name:<34.34} {col}{status:<7}{_C.RESET} {energy}  {r.force_field:<10.10} "
            f"{','.join(r.outputs.keys())}",
            flush=True,
        )
    if any(r.status != "ok" for r in results):
        print(f"  {_C.DIM}failures are detailed in the log file and in the summary CSV{_C.RESET}", flush=True)


# ===========================================================================
# CLI
# ===========================================================================

EPILOG = """examples:
  %(prog)s engines
  %(prog)s fetch -i admet_table.csv --source pubchem --id-column CID -o results
  %(prog)s fetch -i smiles_folder --source smiles -o results --fetch-folder raw_ligands
  %(prog)s optimize -i results/1_fetched --engine rdkit --force-field mmff94s --conformers 5
  %(prog)s convert -i results/2_optimized --formats mol2,pdbqt,pdb,sdf --charges gasteiger
  %(prog)s run -i admet_table.csv --source pubchem --id-column CID -o results -y
  %(prog)s package my_pkg && pip install my_pkg

identifier columns are detected automatically; when a flag is missing the
program asks interactively for it (paths, folder names, source database,
engine, force field, formats, ...). Use -y/--yes to accept defaults instead.
"""

INPUT_HELP = (
    "input: a table file (CSV/TSV/TXT/XLSX, e.g. an ADMET table) or a directory "
    "with .smi/.smiles files, structure files (.sdf/.mol/.mol2) or tables"
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=PROGRAM,
        description="LigandX - automated ligand preparation pipeline for molecular "
                    "docking: remote fetching (PubChem/ChemSpider/ChEMBL), 3D generation, "
                    "force-field optimization (MMFF94s/MMFF94/UFF/GAFF/Ghemical) and "
                    "conversion to docking formats (MOL2, PDBQT, SDF, PDB, MOL).",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", metavar="<command>")

    # ---------------- fetch ----------------
    p = sub.add_parser("fetch", help="download structures + properties from PubChem / ChemSpider / ChEMBL (or read local SMILES)",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", metavar="PATH", help=INPUT_HELP)
    p.add_argument("-s", "--source", choices=list(SOURCES), metavar="NAME",
                   help="remote database: pubchem | chemspider | chembl | smiles (local)")
    p.add_argument("-c", "--id-column", metavar="NAME", help="table column that contains the ligand identifiers")
    p.add_argument("-n", "--name-column", metavar="NAME", help="optional table column with ligand names (for file names)")
    p.add_argument("-o", "--out-dir", metavar="PATH", default=None,
                   help="project base folder where results are saved")
    p.add_argument("--fetch-folder", default=None, metavar="NAME",
                   help="name of the folder for downloaded structures (default: 1_fetched)")
    p.add_argument("-d", "--dimension", choices=["auto", "3d", "2d"], default=None,
                   help="preferred structure dimension from the database (default: auto = 3D with 2D fallback)")
    p.add_argument("-w", "--workers", type=int, default=None, metavar="N",
                   help="parallel download workers (default: 4)")
    p.add_argument("--chemspider-key", default=None, metavar="KEY",
                   help="RSC ChemSpider API key (or set CHEMSPIDER_API_KEY)")
    p.add_argument("-y", "--yes", action="store_true", help="accept defaults without asking (non-interactive)")

    # ---------------- optimize ----------------
    p = sub.add_parser("optimize", help="generate 3D coordinates and geometry-optimize ligands",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", metavar="DIR", help="folder with the fetched structures (.sdf/.mol/.smi/...)")
    p.add_argument("-o", "--out-dir", metavar="PATH", default=None, help="project base output folder")
    p.add_argument("--folder", default=None, metavar="NAME", help="name of the optimized structures folder (default: 2_optimized)")
    p.add_argument("-e", "--engine", choices=["rdkit", "openbabel"], default=None,
                   help="optimization engine (default: rdkit)")
    p.add_argument("-f", "--force-field", choices=RDKIT_FORCE_FIELDS + ["gaff", "ghemical"], default=None,
                   help="force field: mmff94s | mmff94 | uff | gaff | ghemical (default: mmff94s)")
    p.add_argument("--strategy", choices=["auto", "strict"], default=None,
                   help="auto = fall back mmff94s -> mmff94 -> uff when a molecule is not parameterized (default); strict = selected force field only")
    p.add_argument("--conformers", type=int, default=None, metavar="N",
                   help="number of ETKDGv3 conformers to generate; the lowest-energy one is kept (default: 1, RDKit engine only)")
    p.add_argument("--max-iters", type=int, default=None, metavar="N", help="max optimization iterations (default: 500)")
    p.add_argument("--no-hydrogens", action="store_true", help="do not add explicit hydrogens before optimizing")
    p.add_argument("--reembed", action="store_true", help="regenerate 3D coordinates even if the downloaded structure is already 3D")
    p.add_argument("--seed", type=int, default=None, metavar="N", help="random seed for ETKDG (default: 42)")
    p.add_argument("-w", "--workers", type=int, default=None, metavar="N", help="parallel processes (default: number of CPUs, max 8)")
    p.add_argument("-y", "--yes", action="store_true", help="accept defaults without asking (non-interactive)")

    # ---------------- convert ----------------
    p = sub.add_parser("convert", help="convert optimized ligands to docking formats",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", metavar="DIR", help="folder with the optimized .sdf structures")
    p.add_argument("-o", "--out-dir", metavar="PATH", default=None, help="project base output folder")
    p.add_argument("--folder", default=None, metavar="NAME", help="name of the docking formats folder (default: 3_docking)")
    p.add_argument("-f", "--formats", default=None, metavar="LIST",
                   help="comma separated formats: mol2,pdbqt,sdf,pdb,mol (default: all five; MOL2 always included)")
    p.add_argument("-e", "--engine", choices=["rdkit", "openbabel"], default=None,
                   help="conversion engine (default: rdkit built-in writers; openbabel uses the obabel executable)")
    p.add_argument("--pdbqt-backend", choices=["auto", "meeko", "openbabel", "builtin"], default=None,
                   help="PDBQT writer: auto | meeko (flexible, recommended for Vina) | openbabel | builtin (rigid) (default: auto)")
    p.add_argument("--charges", choices=["gasteiger", "mmff", "none"], default=None,
                   help="partial charges written in MOL2 (default: gasteiger)")
    p.add_argument("--flat", action="store_true", help="write all formats into one folder instead of one subfolder per format")
    p.add_argument("--v3000", action="store_true", help="force V3000 for SDF/MOL output")
    p.add_argument("--overwrite", action="store_true", help="overwrite existing output files")
    p.add_argument("-w", "--workers", type=int, default=None, metavar="N", help="parallel processes (default: number of CPUs, max 8)")
    p.add_argument("-y", "--yes", action="store_true", help="accept defaults without asking (non-interactive)")

    # ---------------- run ----------------
    p = sub.add_parser("run", help="full pipeline: fetch -> optimize -> convert",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", metavar="PATH", help=INPUT_HELP)
    p.add_argument("-s", "--source", choices=list(SOURCES), metavar="NAME",
                   help="remote database: pubchem | chemspider | chembl | smiles (local)")
    p.add_argument("-c", "--id-column", metavar="NAME", help="table column that contains the ligand identifiers")
    p.add_argument("-n", "--name-column", metavar="NAME", help="optional table column with ligand names")
    p.add_argument("-o", "--out-dir", metavar="PATH", default=None, help="project base output folder")
    p.add_argument("--fetch-folder", default=None, metavar="NAME", help="folder for downloaded structures (default: 1_fetched)")
    p.add_argument("--optimized-folder", default=None, metavar="NAME", help="folder for optimized structures (default: 2_optimized)")
    p.add_argument("--formats-folder", default=None, metavar="NAME", help="folder for docking files (default: 3_docking)")
    p.add_argument("-d", "--dimension", choices=["auto", "3d", "2d"], default=None,
                   help="preferred structure dimension from the database (default: auto)")
    p.add_argument("-e", "--engine", choices=["rdkit", "openbabel"], default=None,
                   help="engine for optimization and conversion (default: rdkit)")
    p.add_argument("--force-field", choices=RDKIT_FORCE_FIELDS + ["gaff", "ghemical"], default=None,
                   help="optimization force field (default: mmff94s)")
    p.add_argument("--strategy", choices=["auto", "strict"], default=None, help="force-field fallback strategy (default: auto)")
    p.add_argument("--conformers", type=int, default=None, metavar="N", help="conformers per ligand, lowest energy kept (default: 1)")
    p.add_argument("--max-iters", type=int, default=None, metavar="N", help="max optimization iterations (default: 500)")
    p.add_argument("--no-hydrogens", action="store_true", help="do not add explicit hydrogens before optimizing")
    p.add_argument("--reembed", action="store_true", help="regenerate 3D coordinates even if already 3D")
    p.add_argument("--seed", type=int, default=None, metavar="N", help="random seed for ETKDG (default: 42)")
    p.add_argument("--formats", default=None, metavar="LIST",
                   help="comma separated output formats: mol2,pdbqt,sdf,pdb,mol (default: all five)")
    p.add_argument("--pdbqt-backend", choices=["auto", "meeko", "openbabel", "builtin"], default=None,
                   help="PDBQT writer (default: auto = meeko if installed)")
    p.add_argument("--charges", choices=["gasteiger", "mmff", "none"], default=None,
                   help="partial charges for MOL2 (default: gasteiger)")
    p.add_argument("--flat", action="store_true", help="one folder for all formats instead of per-format subfolders")
    p.add_argument("--v3000", action="store_true", help="force V3000 for SDF/MOL output")
    p.add_argument("--overwrite", action="store_true", help="overwrite existing output files")
    p.add_argument("--chemspider-key", default=None, metavar="KEY", help="RSC ChemSpider API key (or set CHEMSPIDER_API_KEY)")
    p.add_argument("-w", "--workers", type=int, default=None, metavar="N", help="parallel workers (default: 4 download, CPUs optimize)")
    p.add_argument("-y", "--yes", action="store_true", help="accept defaults without asking (non-interactive)")

    # ---------------- engines ----------------
    sub.add_parser("engines", help="show available engines (RDKit / Open Babel / Meeko) and force fields")

    # ---------------- package ----------------
    p = sub.add_parser("package", help="build a pip/conda installable package from this single file",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("target", nargs="?", default=None, metavar="DIR",
                   help="folder to create (default: ligandx_package)")
    p.add_argument("--name", default=None, metavar="NAME",
                   help="distribution name (default: ligandx)")
    p.add_argument("-y", "--yes", action="store_true", help="accept defaults without asking")

    return parser


# ---------------------------------------------------------------------------
# Shared interactive configuration helpers
# ---------------------------------------------------------------------------


def _flag_or_prompt(value: Any, prompt_fn: Callable[[], Any], yes: bool, default_value: Any) -> Any:
    """Use the CLI flag; otherwise ask (or take the default with -y)."""
    if value is not None:
        return value
    if yes:
        return default_value
    return prompt_fn()


def _ask_workers(current: Optional[int], default: int, yes: bool) -> int:
    if current is not None:
        return max(1, current)
    if yes:
        return default
    return ask_int("How many parallel workers", default=default, lo=1, hi=32)


def _engine_options() -> List[Tuple[str, str]]:
    engines = detect_engines()
    options = [("rdkit", f"RDKit {engines['rdkit']['version']} - MMFF94s, MMFF94, UFF + ETKDGv3 3D")]
    if engines["openbabel"]["available"]:
        options.append(
            ("openbabel", f"Open Babel {engines['openbabel']['version']} - MMFF94s, MMFF94, UFF, GAFF, Ghemical")
        )
    return options


def _ask_engine(flag_value: Optional[str], yes: bool) -> str:
    if flag_value:
        return flag_value
    if yes:
        return "rdkit"
    options = _engine_options()
    if len(options) == 1:
        c_info(f"Only one engine available: {options[0][0]}")
        return options[0][0]
    return ask_choice("Which engine do you want to use?", options, default_value="rdkit")


def _ask_force_field(flag_value: Optional[str], engine: str, yes: bool) -> str:
    ffs = RDKIT_FORCE_FIELDS if engine == "rdkit" else OBABEL_FORCE_FIELDS
    if flag_value:
        if flag_value not in ffs:
            raise LigandXError(
                f"Force field '{flag_value}' is not available with engine '{engine}'. "
                f"Available: {', '.join(ffs)}"
            )
        return flag_value
    if yes:
        return "mmff94s"
    labels = {
        "mmff94s": "MMFF94s (static MMFF, recommended for ligand preparation)",
        "mmff94": "MMFF94 (dynamic MMFF variant)",
        "uff": "UFF (Universal Force Field, covers all elements)",
        "gaff": "GAFF (General AMBER Force Field, Open Babel only)",
        "ghemical": "Ghemical (Open Babel only)",
    }
    options = [(ff, labels[ff]) for ff in ffs]
    return ask_choice("Which force field should be used for the geometry optimization?",
                      options, default_value="mmff94s")


def _resolve_out_base(flag_value: Optional[str], yes: bool) -> Path:
    if flag_value:
        return Path(flag_value).expanduser().resolve()
    if yes:
        return default_state_base()
    return ask_out_dir(
        "Where should the LigandX project folder be created?",
        str(default_state_base()),
    )


def _resolve_input_dir(flag_value: Optional[str], state_key: str, yes: bool,
                       question: str) -> Path:
    if flag_value:
        return Path(flag_value).expanduser().resolve()
    default = ""
    state = load_state(default_state_base())
    if state and state.get(state_key):
        default = str(state[state_key])
    if yes:
        if default:
            return Path(default)
        raise LigandXError("Missing --input folder (no previous stage found in the default project folder).")
    return ask_existing_path(question, default=default, kind="dir")


# ---------------------------------------------------------------------------
# Input + source resolution shared by fetch and run
# ---------------------------------------------------------------------------


def _resolve_fetch_input(args) -> Tuple[List[CompoundRecord], str, List[str]]:
    """Returns (records, id_kind, plan lines). Handles all interactive questions."""
    if not args.input:
        if args.yes:
            raise LigandXError("Missing --input (table file or directory).")
        input_path = ask_existing_path(
            "Where are your ligands? (directory with SMILES files/tables, or a table file)",
            kind="either",
        )
    else:
        input_path = Path(args.input).expanduser().resolve()
        if not input_path.exists():
            raise LigandXError(f"Input path does not exist: {input_path}")

    spec = gather_input(input_path, interactive=not args.yes)
    plan: List[str] = [f"Input: {input_path}"]

    if spec.mode == "structures":
        c_info("The input already contains structure files - remote fetching is not needed.")
        raise _StructuresFound(spec)

    if spec.mode == "table":
        df = spec.df
        candidates = detect_id_candidates(df)
        if args.id_column:
            if args.id_column not in df.columns:
                raise LigandXError(
                    f"Column '{args.id_column}' not found. Available: {', '.join(map(str, df.columns))}"
                )
            id_column = args.id_column
        else:
            if args.yes:
                id_column = str(candidates[0]["column"])
                c_info(f"Using identifier column '{id_column}' (best match)")
            else:
                options = []
                for cand in candidates:
                    note = f" -> looks like {cand['detail']}" if cand["kind"] != "unknown" else ""
                    options.append((str(cand["column"]), f"{cand['column']}{note}"))
                id_column = ask_choice(
                    "Which table column contains the ligand identifiers?",
                    options,
                    default_value=str(candidates[0]["column"]),
                )
        kind = candidates and next(c["kind"] for c in candidates if c["column"] == id_column) or "unknown"
        # re-classify straight from the chosen column for reliability
        kind, detail = classify_ids(df[id_column].dropna().astype(str).head(200))
        c_info(f"Identifier column '{id_column}' recognized as: {detail}")
        plan.append(f"Identifier column: {id_column} ({detail})")

        name_column = args.name_column
        if name_column and name_column not in df.columns:
            raise LigandXError(f"Name column '{name_column}' not found in the table.")
        if name_column is None and not args.yes:
            name_like = [
                str(c) for c in df.columns
                if any(w in str(c).lower() for w in ("name", "title", "compound", "ligand", "drug"))
                and str(c) != id_column
            ]
            options = [("", "None - use the identifiers for file names")]
            options += [(str(c), str(c)) for c in df.columns if str(c) != id_column]
            default = name_like[0] if name_like else ""
            picked = ask_choice(
                "Optional: which column contains ligand names (used for file names)?",
                options,
                default_value=default,
            )
            name_column = picked or None
        records, kind = records_from_table(df, id_column, name_column, args.source or "")
        if name_column:
            plan.append(f"Name column: {name_column}")
        plan.append(f"Molecules to process: {len(records)}")
        return records, kind, plan

    # smiles files mode
    kind = "smiles"
    plan.append(f"Local SMILES files: {len(spec.records)} molecule(s)")
    return spec.records, kind, plan


class _StructuresFound(Exception):
    """Internal control flow: input already contains structure files."""

    def __init__(self, spec: InputSpec):
        super().__init__("structures found")
        self.spec = spec


def _resolve_source(args, kind: str, plan: List[str]) -> str:
    if args.source:
        source = args.source
        c_info(f"Using source database: {SOURCES[source]['label']}")
    else:
        if args.yes:
            source = SOURCE_CHOICES_FOR_KIND.get(kind, [("pubchem", "")])[0][0]
            c_info(f"Using source database: {SOURCES[source]['label']}")
        else:
            options = SOURCE_CHOICES_FOR_KIND.get(kind, [("pubchem", "PubChem")])
            question = {
                "numeric": "These IDs are integers. Do they come from PubChem (CIDs) or ChemSpider (record IDs)?",
                "chembl": "These are ChEMBL IDs. Use the ChEMBL database?",
                "smiles": "These look like SMILES. Build the structures locally or search a database with them?",
                "name": "These look like compound names. Which database should be searched by name?",
                "inchikey": "These are InChIKeys. Use PubChem to look them up?",
            }.get(kind, "Where do these identifiers come from?")
            source = ask_choice(question, options, default_value=options[0][0])
    plan.append(f"Source: {SOURCES[source]['label']}")
    return source


def _resolve_chemspider_key(args, yes: bool) -> str:
    key = args.chemspider_key or os.environ.get("CHEMSPIDER_API_KEY", "")
    if key:
        c_info("Using ChemSpider API key from " + ("command line" if args.chemspider_key else "environment CHEMSPIDER_API_KEY"))
        return key
    if yes:
        raise LigandXError(
            "ChemSpider needs an RSC API key: pass --chemspider-key or set CHEMSPIDER_API_KEY."
        )
    key = ask_string(
        "Enter your RSC ChemSpider API key (https://www.rsc.org/chemical-safety-and-security/... developer portal)",
        default="",
    )
    if not key:
        raise LigandXError("A ChemSpider API key is required.")
    return key


def _parse_formats(raw: Optional[str], allowed: Sequence[str]) -> List[str]:
    formats = [f.strip().lower() for f in (raw or "").split(",") if f.strip()]
    bad = [f for f in formats if f not in allowed]
    if bad:
        raise LigandXError(f"Unknown format(s): {', '.join(bad)}. Available: {', '.join(allowed)}")
    if not formats:
        raise LigandXError("No output format selected.")
    if "mol2" not in formats:
        c_warn("MOL2 was not selected - adding it (MOL2 is always produced).")
        formats.insert(0, "mol2")
    return formats


def _ask_formats(raw: Optional[str], yes: bool) -> List[str]:
    allowed = ["mol2", "pdbqt", "sdf", "pdb", "mol"]
    if raw:
        return _parse_formats(raw, allowed)
    if yes:
        return list(allowed)
    labels = {
        "mol2": "MOL2 - SYBYL mol2 with atom types and partial charges (always included)",
        "pdbqt": "PDBQT - AutoDock Vina format (torsion tree via meeko/openbabel)",
        "sdf": "SDF - optimized structure with energy as SD property",
        "pdb": "PDB - standard format for visualization/HADDOCK",
        "mol": "MOL - MDL V2000/V3000",
    }
    picked = ask_multi_choice(
        "Which output formats do you need? (MOL2 is added automatically if missing)",
        [(f, labels[f]) for f in allowed],
        default_values=["mol2", "pdbqt", "sdf", "pdb", "mol"],
    )
    return _parse_formats(",".join(picked), allowed)


def _ask_pdbqt_backend(raw: Optional[str], yes: bool) -> str:
    if raw:
        return raw
    if yes:
        return "auto"
    engines = detect_engines()
    options = [("auto", "auto - best available (meeko > openbabel > builtin)")]
    if MEEKO_OK:
        options.append(("meeko", "meeko - flexible ligands for AutoDock Vina (recommended)"))
    if engines["openbabel"]["available"]:
        options.append(("openbabel", "openbabel - flexible ligands through obabel"))
    options.append(("builtin", "builtin - rigid PDBQT written by LigandX itself"))
    return ask_choice("Which PDBQT writer should be used?", options, default_value="auto")


# ---------------------------------------------------------------------------
# Subcommand implementations
# ---------------------------------------------------------------------------


def cmd_fetch(args) -> int:
    interactive = not args.yes
    try:
        records, kind, plan = _resolve_fetch_input(args)
        source = _resolve_source(args, kind, plan)
        api_key = _resolve_chemspider_key(args, args.yes) if source == "chemspider" else ""
        out_base = _resolve_out_base(args.out_dir, args.yes)
        folder = _flag_or_prompt(
            args.fetch_folder,
            lambda: ask_folder_name("Name for the folder with the downloaded structures", "1_fetched"),
            args.yes, "1_fetched",
        )
        dimension = _flag_or_prompt(
            args.dimension,
            lambda: ask_choice(
                "Which structure dimension should be requested from the database?",
                [("auto", "auto - 3D when available, 2D otherwise (recommended)"),
                 ("3d", "3D only (molecules without 3D records will fail)"),
                 ("2d", "2D only (3D will be generated later during optimization)")],
                "auto",
            ),
            args.yes, "auto",
        )
        workers = _ask_workers(args.workers, 4, args.yes)
    except _StructuresFound as found:
        spec = found.spec
        c_info(
            f"{len(spec.structure_files)} structure file(s) found in the input; "
            "run 'python LigandX.py optimize -i <that folder>' to continue from there."
        )
        return 0

    cfg = FetchConfig(source=source, dimension=dimension, workers=workers,
                      api_key=api_key, out_base=out_base, folder=folder)
    plan += [
        f"Project folder: {out_base}",
        f"Structures folder: {folder}",
        f"Workers: {workers}",
    ]
    if interactive:
        confirm_plan(plan)

    logger = RunLogger(out_base)
    try:
        results, fetch_dir = stage_fetch(records, cfg, logger)
        save_state(out_base, base=str(out_base), fetch_dir=str(fetch_dir))
        csv_path = write_summary_csv(results, out_base / "summary_fetch.csv")
        print_summary_table(results, "fetch")
    finally:
        logger.close()
    c_next_steps(
        [
            f"Structures and properties saved in: {fetch_dir}",
            f"Report: {csv_path}",
            "Next: optimize the ligands ->  python LigandX.py optimize -i " + f'"{fetch_dir}"',
        ]
    )
    return 0 if all(r.status == "ok" for r in results) else 1


def cmd_optimize(args) -> int:
    require_rdkit()
    interactive = not args.yes
    input_dir = _resolve_input_dir(
        args.input, "fetch_dir", args.yes,
        "Which folder contains the structures to optimize?",
    )
    engine = _ask_engine(args.engine, args.yes)
    force_field = _ask_force_field(args.force_field, engine, args.yes)
    if interactive:
        strategy = _flag_or_prompt(
            args.strategy,
            lambda: ask_choice(
                "Force field strategy for molecules that are not parameterized?",
                [("auto", "auto - automatically fall back MMFF94s -> MMFF94 -> UFF"),
                 ("strict", "strict - fail molecules not compatible with the selected force field")],
                "auto",
            ),
            args.yes, "auto",
        )
        conformers = _flag_or_prompt(
            args.conformers,
            lambda: ask_int(
                "How many conformers per ligand? (lowest-energy conformer is kept; 1 = single conformer)",
                default=1, lo=1, hi=100,
            ),
            args.yes, 1,
        )
    else:
        strategy = args.strategy or "auto"
        conformers = args.conformers or 1
    if conformers > 1 and engine == "openbabel":
        c_warn("Multi-conformer generation is only available with the RDKit engine; continuing with 1 conformer.")
        conformers = 1

    out_base = _resolve_out_base(args.out_dir, args.yes)
    folder = _flag_or_prompt(
        args.folder,
        lambda: ask_folder_name("Name for the folder with the optimized structures", "2_optimized"),
        args.yes, "2_optimized",
    )
    workers = _ask_workers(args.workers, min(os.cpu_count() or 2, 8), args.yes)
    max_iters = args.max_iters or 500
    seed = args.seed if args.seed is not None else 42
    add_h = not args.no_hydrogens

    cfg = OptimizeConfig(engine=engine, force_field=force_field, strategy=strategy,
                         conformers=conformers, max_iters=max_iters, add_h=add_h,
                         reembed=args.reembed, seed=seed, workers=workers,
                         out_base=out_base, folder=folder)
    if interactive:
        confirm_plan(
            [
                f"Input: {input_dir}",
                f"Engine: {engine} | Force field: {force_field} | Strategy: {strategy}",
                f"Conformers: {conformers} | Max iterations: {max_iters} | Seed: {seed}",
                f"Project folder: {out_base} | Optimized folder: {folder}",
                f"Workers: {workers}",
            ]
        )

    logger = RunLogger(out_base)
    try:
        results, opt_dir = stage_optimize(input_dir, cfg, logger)
        save_state(out_base, base=str(out_base), optimized_dir=str(opt_dir))
        csv_path = write_summary_csv(results, out_base / "summary_optimize.csv")
        print_summary_table(results, "optimize")
    finally:
        logger.close()
    c_next_steps(
        [
            f"Optimized 3D structures saved in: {opt_dir}",
            f"Report: {csv_path}",
            "Next: convert to docking formats ->  python LigandX.py convert -i " + f'"{opt_dir}"',
        ]
    )
    return 0 if all(r.status == "ok" for r in results) else 1


def cmd_convert(args) -> int:
    require_rdkit()
    interactive = not args.yes
    input_dir = _resolve_input_dir(
        args.input, "optimized_dir", args.yes,
        "Which folder contains the optimized SDF structures?",
    )
    formats = _ask_formats(args.formats, args.yes)
    engine = _ask_engine(args.engine, args.yes)
    pdbqt_backend = _ask_pdbqt_backend(args.pdbqt_backend, args.yes) if "pdbqt" in formats else "auto"
    charges = _flag_or_prompt(
        args.charges,
        lambda: ask_choice(
            "Which partial charges should be written into the MOL2 files?",
            [("gasteiger", "Gasteiger (standard for docking)"),
             ("mmff", "MMFF94s partial charges"),
             ("none", "none (all charges = 0)")],
            "gasteiger",
        ),
        args.yes, "gasteiger",
    )
    per_format = not args.flat
    if interactive:
        per_format = ask_yes_no(
            "Create one subfolder per format (mol2/, pdbqt/, ...)?", True
        )

    out_base = _resolve_out_base(args.out_dir, args.yes)
    folder = _flag_or_prompt(
        args.folder,
        lambda: ask_folder_name("Name for the folder with the docking files", "3_docking"),
        args.yes, "3_docking",
    )
    workers = _ask_workers(args.workers, min(os.cpu_count() or 2, 8), args.yes)

    cfg = ConvertConfig(engine=engine, formats=formats, pdbqt_backend=pdbqt_backend,
                        charges=charges, per_format=per_format, v3000=args.v3000,
                        overwrite=args.overwrite, workers=workers,
                        out_base=out_base, folder=folder)
    if interactive:
        confirm_plan(
            [
                f"Input: {input_dir}",
                f"Engine: {engine} | Formats: {', '.join(formats)}",
                f"PDBQT backend: {pdbqt_backend} | Charges: {charges}",
                f"Project folder: {out_base} | Docking folder: {folder}",
            ]
        )

    logger = RunLogger(out_base)
    try:
        results, conv_dir = stage_convert(input_dir, cfg, logger)
        save_state(out_base, base=str(out_base), formats_dir=str(conv_dir))
        csv_path = write_summary_csv(results, out_base / "summary_convert.csv")
        print_summary_table(results, "convert")
    finally:
        logger.close()
    pdbqt_hint = (
        "Use the PDBQT files with AutoDock Vina:  vina --ligand ligand.pdbqt "
        "--receptor protein.pdbqt --out out.pdbqt"
        if "pdbqt" in formats
        else "MOL2 files are ready for AutoDock Tools / LeDock / PLANTS / rDock ..."
    )
    c_next_steps(
        [
            f"Docking-ready files saved in: {conv_dir}",
            f"Report: {csv_path}",
            pdbqt_hint,
        ]
    )
    return 0 if all(r.status == "ok" for r in results) else 1


def cmd_run(args) -> int:
    interactive = not args.yes
    c_title(f"{PROGRAM} v{__version__} ({__codename__})")

    # ----- stage 1: fetch -----
    fetch_results: List[MoleculeResult] = []
    structures_dir: Optional[Path] = None
    try:
        records, kind, plan = _resolve_fetch_input(args)
        source = _resolve_source(args, kind, plan)
        api_key = _resolve_chemspider_key(args, args.yes) if source == "chemspider" else ""
        out_base = _resolve_out_base(args.out_dir, args.yes)
        fetch_folder = _flag_or_prompt(
            args.fetch_folder,
            lambda: ask_folder_name("Name for the folder with the downloaded structures", "1_fetched"),
            args.yes, "1_fetched",
        )
        dimension = args.dimension or ("auto" if args.yes else None) or (
            ask_choice(
                "Which structure dimension should be requested from the database?",
                [("auto", "auto - 3D when available, 2D otherwise"),
                 ("3d", "3D only"), ("2d", "2D only")],
                "auto",
            ) if not args.yes else "auto"
        )
        workers_fetch = _ask_workers(args.workers, 4, args.yes)
        if interactive:
            confirm_plan(plan + [f"Project folder: {out_base}"])
        logger = RunLogger(out_base)
        cfg_fetch = FetchConfig(source=source, dimension=dimension, workers=workers_fetch,
                                api_key=api_key, out_base=out_base, folder=fetch_folder)
        fetch_results, fetch_dir = stage_fetch(records, cfg_fetch, logger)
        save_state(out_base, base=str(out_base), fetch_dir=str(fetch_dir))
        input_dir = fetch_dir
        if not any(r.status == "ok" for r in fetch_results):
            raise LigandXError(
                "No molecule could be fetched. Check the identifiers, the chosen "
                "source database and the network connection; details are in the "
                "log file and in summary_fetch.csv."
            )
    except _StructuresFound as found:
        spec = found.spec
        c_info("Input already contains structures - starting the pipeline at the optimization step.")
        structures_dir = spec.input_path if spec.input_path.is_dir() else spec.input_path.parent
        if len(spec.structure_files) > 0 and spec.table_path is None and not spec.records:
            structures_dir = spec.structure_files[0].parent
        out_base = _resolve_out_base(args.out_dir, args.yes)
        input_dir = structures_dir
        logger = RunLogger(out_base)

    # ----- stages 2 + 3: optimize and convert (logger always closed) -----
    try:
        require_rdkit()
        engine = _ask_engine(args.engine, args.yes)
        force_field = _ask_force_field(args.force_field, engine, args.yes)
        strategy = args.strategy or "auto"
        conformers = args.conformers or 1
        if conformers > 1 and engine == "openbabel":
            c_warn("Multi-conformer generation needs the RDKit engine; using 1 conformer.")
            conformers = 1
        if interactive:
            strategy = _flag_or_prompt(
                args.strategy,
                lambda: ask_choice(
                    "Force field strategy?",
                    [("auto", "auto - fall back MMFF94s -> MMFF94 -> UFF"),
                     ("strict", "strict - selected force field only")],
                    "auto",
                ), args.yes, "auto")
            conformers = _flag_or_prompt(
                args.conformers,
                lambda: ask_int("Conformers per ligand (lowest energy kept)", 1, 1, 100),
                args.yes, 1,
            )
        optimized_folder = _flag_or_prompt(
            args.optimized_folder,
            lambda: ask_folder_name("Name for the folder with the optimized structures", "2_optimized"),
            args.yes, "2_optimized",
        )
        workers_opt = _ask_workers(args.workers, min(os.cpu_count() or 2, 8), args.yes)
        cfg_opt = OptimizeConfig(
            engine=engine, force_field=force_field, strategy=strategy,
            conformers=conformers, max_iters=args.max_iters or 500,
            add_h=not args.no_hydrogens, reembed=args.reembed,
            seed=args.seed if args.seed is not None else 42,
            workers=workers_opt, out_base=out_base, folder=optimized_folder,
        )
        if interactive:
            confirm_plan(
                [
                    f"Input: {input_dir}",
                    f"Engine: {engine} | Force field: {force_field} | Conformers: {conformers}",
                    f"Optimized folder: {optimized_folder}",
                ]
            )
        opt_results, opt_dir = stage_optimize(input_dir, cfg_opt, logger)
        save_state(out_base, base=str(out_base), optimized_dir=str(opt_dir))

        # ----- stage 3: convert -----
        formats = _ask_formats(args.formats, args.yes)
        convert_engine = args.engine or engine
        pdbqt_backend = (
            _ask_pdbqt_backend(args.pdbqt_backend, args.yes) if "pdbqt" in formats else "auto"
        )
        charges = args.charges or "gasteiger"
        if interactive and args.charges is None:
            charges = ask_choice(
                "Which partial charges should be written into the MOL2 files?",
                [("gasteiger", "Gasteiger (standard for docking)"),
                 ("mmff", "MMFF94s partial charges"), ("none", "none")],
                "gasteiger",
            )
        per_format = not args.flat
        if interactive:
            per_format = ask_yes_no("Create one subfolder per format?", True)
        formats_folder = _flag_or_prompt(
            args.formats_folder,
            lambda: ask_folder_name("Name for the folder with the docking files", "3_docking"),
            args.yes, "3_docking",
        )
        cfg_conv = ConvertConfig(
            engine=convert_engine, formats=formats, pdbqt_backend=pdbqt_backend,
            charges=charges, per_format=per_format, v3000=args.v3000,
            overwrite=args.overwrite,
            workers=_ask_workers(args.workers, min(os.cpu_count() or 2, 8), args.yes),
            out_base=out_base, folder=formats_folder,
        )
        if interactive:
            confirm_plan(
                [
                    f"Input: {opt_dir}",
                    f"Engine: {convert_engine} | Formats: {', '.join(formats)}",
                    f"Docking folder: {formats_folder}",
                ]
            )
        conv_results, conv_dir = stage_convert(opt_dir, cfg_conv, logger)
        save_state(out_base, base=str(out_base), formats_dir=str(conv_dir))

        # ----- combined report -----
        combined = combine_results([fetch_results, opt_results, conv_results])
        csv_path = write_summary_csv(combined, out_base / "summary.csv")
        print_summary_table(combined, "full pipeline")
        logger.log("INFO", "run finished")
        logger.close()
        c_next_steps(
            [
                f"Project folder: {out_base}",
                f"Optimized structures: {opt_dir}",
                f"Docking-ready files: {conv_dir}",
                f"Summary report: {csv_path}",
                f"Detailed log: {logger.path}",
                "PDBQT files can be used directly with AutoDock Vina:  vina --ligand <ligand.pdbqt> ...",
            ]
        )
        return 0 if all(r.status == "ok" for r in combined) else 1

    finally:
        logger.close()


def cmd_engines(_args) -> int:
    engines = detect_engines()
    c_title(f"{PROGRAM} v{__version__} - available engines")
    rows = [
        ("RDKit", engines["rdkit"]),
        ("Open Babel", engines["openbabel"]),
        ("Meeko", engines["meeko"]),
    ]
    for name, info in rows:
        status = f"{_C.GREEN}available{_C.RESET}" if info["available"] else f"{_C.YELLOW}missing{_C.RESET}"
        version = info.get("version", "")
        print(f"  {name:<12} {version:<18} {status}", flush=True)
        ffs = info.get("force_fields") or []
        if ffs:
            print(f"  {'':<12} force fields: {', '.join(OBABEL_FF_NAMES.get(f, f.upper()) for f in ffs)}", flush=True)
        if info.get("detail"):
            print(f"  {'':<12} {info['detail']}", flush=True)
    print(
        "\n  Optimization engines: RDKit (MMFF94s/MMFF94/UFF, ETKDGv3) and/or Open Babel\n"
        "  (MMFF94s/MMFF94/UFF/GAFF/Ghemical). PDBQT: meeko (flexible, recommended),\n"
        "  openbabel (flexible) or the LigandX built-in writer (rigid).\n",
        flush=True,
    )
    if any(not info["available"] for _, info in rows):
        print(
            "  Install the missing engines with:\n"
            "      conda install -c conda-forge rdkit openbabel meeko\n"
            "    or pip install rdkit meeko gemmi pandas openpyxl\n",
            flush=True,
        )
    return 0


# ---------------------------------------------------------------------------
# Packaging (pip / conda) - keeps LigandX a single .py file
# ---------------------------------------------------------------------------

_PYPROJECT_TEMPLATE = '''[build-system]
requires = ["setuptools>=61"]
build-backend = "setuptools.build_meta"

[project]
name = "{dist_name}"
version = "{version}"
description = "LigandX - automated ligand preparation pipeline for molecular docking (fetch, optimize, convert)"
readme = "README.md"
requires-python = ">=3.8"
license = {{ text = "MIT" }}
authors = [
{{ name = "Xavier Clemente García Cevallos" }},
]
keywords = ["molecular-docking", "ligand-preparation", "cheminformatics", "rdkit"]
dependencies = [
    "rdkit",
    "pandas",
    "openpyxl",
    "requests",
]

[project.urls]
Homepage = "https://xavierclementegarcia.github.io/"
Repository = "https://github.com/xavierclementegarcia/LigandX"

[project.optional-dependencies]
pdbqt = ["meeko", "gemmi"]

[project.scripts]
ligandx = "LigandX:main"

[tool.setuptools]
py-modules = ["LigandX"]
'''

_CONDA_META_TEMPLATE = '''package:
  name: {dist_name}
  version: "{version}"
source:
  path: .
build:
  noarch: python
  script: "{{{{ PYTHON }}}} -m pip install . -vv"
  entry_points:
    - ligandx = LigandX:main
requirements:
  host:
    - python >=3.8
    - pip
    - setuptools
  run:
    - python >=3.8
    - rdkit
    - pandas
    - openpyxl
    - requests
    - meeko
    - gemmi
    - openbabel
about:
  home: https://github.com/xavierclementegarcia/LigandX
  license: MIT
  summary: "Automated ligand preparation pipeline for molecular docking"
'''

_PACKAGE_README = '''# LigandX v{version}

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
    conda install --use-local {dist_name}

or directly:

    conda install -c conda-forge rdkit pandas openpyxl meeko gemmi openbabel
    pip install .

## Optional engines

- Open Babel (GAFF / Ghemical force fields, extra conversions):
  conda install -c conda-forge openbabel
- meeko + gemmi (flexible PDBQT for AutoDock Vina, recommended):
  pip install meeko gemmi
'''


def cmd_package(args) -> int:
    """Write this same LigandX.py + packaging metadata into a folder.

    The generated folder installs with `pip install .` (entry point `ligandx`)
    and contains a conda-build meta.yaml, so the single-file program can also
    be distributed through conda without giving up its single-file nature.
    """
    interactive = not args.yes
    source = Path(__file__).resolve()
    if not source.exists() or source.name != "LigandX.py":
        raise LigandXError(f"cannot locate the LigandX.py source file (got {source})")

    dist_name = args.name or "ligandx"
    if not re.fullmatch(r"[A-Za-z0-9._-]+", dist_name):
        raise LigandXError(f"invalid distribution name '{dist_name}'")

    if args.target:
        target = Path(args.target).expanduser().resolve()
    elif interactive:
        raw = ask_string("Folder for the installable package", default="ligandx_package")
        target = Path(raw).expanduser().resolve()
    else:
        target = Path("ligandx_package").resolve()

    if target.exists() and any(target.iterdir()):
        if interactive and not ask_yes_no(
            f"Folder {target} already exists and is not empty - add/overwrite files there?", False
        ):
            c_info("Aborted; nothing was written.")
            return 0
        c_warn(f"Files will be added to the existing folder {target}")
    ensure_dir(target)

    plan = [
        f"Package folder: {target}",
        f"Distribution name: {dist_name} (entry point: ligandx)",
        f"Version: {__version__}",
        "Files: LigandX.py, pyproject.toml, meta.yaml, README.md",
    ]
    if interactive:
        confirm_plan(plan)

    shutil.copyfile(source, target / "LigandX.py")
    safe_write_text(target / "pyproject.toml", _PYPROJECT_TEMPLATE.format(
        dist_name=dist_name, version=__version__))
    safe_write_text(target / "meta.yaml", _CONDA_META_TEMPLATE.format(
        dist_name=dist_name, version=__version__))
    safe_write_text(target / "README.md", _PACKAGE_README.format(
        dist_name=dist_name, version=__version__))

    c_ok(f"Package written to {target}")
    c_next_steps(
        [
            f"Install with pip:      pip install \"{target}\"",
            f"Then run the tool:      ligandx        (or: python \"{target / 'LigandX.py'}\")",
            f"Conda recipe:           conda build \"{target}\"",
            "The single file keeps working standalone: python LigandX.py",
        ]
    )
    return 0


# ---------------------------------------------------------------------------
# Guided top-level menu (shown when LigandX is started without arguments)
# ---------------------------------------------------------------------------


def interactive_menu() -> int:
    """Guided main menu; every option keeps asking step by step afterwards."""
    options = [
        ("run", "full pipeline (fetch -> optimize -> convert), guided step by step"),
        ("fetch", "fetch structures + properties only"),
        ("optimize", "optimize structures only"),
        ("convert", "convert structures to docking formats only"),
        ("engines", "show installed engines / dependencies"),
        ("package", "build a pip/conda installable package from this file"),
        ("exit", "exit"),
    ]
    while True:
        c_title(f"{PROGRAM} v{__version__} - guided ligand preparation")
        engines = detect_engines()
        marks = " | ".join(
            f"{name}: {'ok' if engines[key]['available'] else 'missing'}"
            for name, key in (("RDKit", "rdkit"), ("Open Babel", "openbabel"), ("Meeko", "meeko"))
        )
        print(f"  engines -> {marks}   (option 5 shows details and install hints)", flush=True)
        choice = ask_choice("What do you want to do?", options, "run")
        if choice == "exit":
            print("Goodbye!")
            return 0
        main([choice])
        if not ask_yes_no("Return to the main menu?", True):
            print("Goodbye!")
            return 0


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "command", None):
        if _can_prompt():
            try:
                return interactive_menu()
            except PromptUnavailable as exc:
                c_fail(str(exc))
                return 2
            except KeyboardInterrupt:
                c_warn("\nInterrupted by user.")
                return 130
        parser.print_help()
        return 2
    commands = {
        "fetch": cmd_fetch,
        "optimize": cmd_optimize,
        "convert": cmd_convert,
        "run": cmd_run,
        "engines": cmd_engines,
        "package": cmd_package,
    }
    if args.command in ("fetch", "optimize", "convert", "run"):
        c_title(f"{PROGRAM} v{__version__} - ligand preparation for molecular docking")
    try:
        return commands[args.command](args)
    except PromptUnavailable as exc:
        c_fail(str(exc))
        return 2
    except LigandXError as exc:
        c_fail(str(exc))
        return 1
    except KeyboardInterrupt:
        c_warn("\nInterrupted by user.")
        return 130
    except Exception as exc:  # unexpected bug: report cleanly, never a bare traceback
        if os.environ.get("LIGANDX_DEBUG"):
            raise
        c_fail(
            f"Unexpected error ({type(exc).__name__}): {exc}\n"
            "This looks like a bug in LigandX. Please re-run with LIGANDX_DEBUG=1 "
            "to obtain the full traceback and report it."
        )
        return 1


if __name__ == "__main__":
    sys.exit(main())
