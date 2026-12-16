"""Shared constants and helpers for the 01_preimplantation Python scripts (00-02)."""

from __future__ import annotations

import logging
import os
import random
import sys
import warnings
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent

OUT_ROOT = Path(os.environ.get("OUT_ROOT", str(REPO_ROOT / "output")))
LOG_DIR = Path(os.environ.get("LOG_DIR", str(REPO_ROOT / "logs")))

OUT_OBJECTS = OUT_ROOT / "01_preimplantation" / "objects"
OUT_TABLES = OUT_ROOT / "01_preimplantation" / "tables"
OUT_FIGS = OUT_ROOT / "01_preimplantation" / "figs"

PRE_INPUT_DIR = os.environ.get("PRE_INPUT_DIR", "").strip()
REF_DIR = Path(os.environ.get("REF_DIR", "").strip() or str(REPO_ROOT / "references"))

BATCH_ORDER = ["capsuled", "uncapsuled", "E-MTAB-3929", "GSE177689"]

# Canonical lineage marker lists used for cluster scoring in 01_preprocessing.py and GSE177689 annotation in 02_integration.py
MARKERS_SAMPLE = {
    "EPI": [
        "KLF17", "KLF4", "NANOG", "NODAL", "POU5F1", "PRDM14", "SOX2", "SUSD2",
        "TDGF1", "TFCP2L1", "DNMT3L", "DPPA3", "DPPA4", "DPPA5", "FGF4", "GDF3",
        "KHDC1L", "LEFTY1", "UTF1", "LEFTY2", "LIN28A",
    ],
    "PrE": [
        "APOE", "COL4A1", "COL4A2", "GATA6", "LAMA1", "FOXA2", "CDH11", "PDGFRA",
        "RSPO3", "SOX17", "SPARC", "COL18A1", "NID2", "APOA1", "GATA4", "TBX3",
        "LRP2",
    ],
    "TE": [
        "CDX2", "TEAD1", "HAND1", "ATP6V1B1", "ATP6V0A4", "CLDN10", "CLDN4",
        "S100P", "FABP3", "GATA2", "GATA3", "VAMP8", "TEAD3", "KRT18", "KRT7",
        "TACSTD2", "CLIC3",
    ],
    "Polar TE": [
        "FGFR2", "CDX1", "NR2F2", "CCR7", "GREM2", "KRT13", "IL6", "GCM1",
        "TBX3", "DAB2", "MUC15", "OVOL1", "KRT23", "MYO10", "PGF", "CGA",
        "PLAC8",
    ],
}

MARKERS_INTEGRATED = {
    ("Polar_TE" if k == "Polar TE" else k): list(v)
    for k, v in MARKERS_SAMPLE.items()
}


def setup_script_env(script_name: str):
    """Create output directories and route stdout, stderr, and logging to a file."""
    for d in (OUT_OBJECTS, OUT_TABLES, OUT_FIGS, LOG_DIR):
        d.mkdir(parents=True, exist_ok=True)
    log_path = LOG_DIR / f"01_preimplantation_{script_name}.log"
    log_fh = open(log_path, "w", buffering=1, encoding="utf-8")
    os.dup2(log_fh.fileno(), 1)
    os.dup2(log_fh.fileno(), 2)
    sys.stdout = log_fh
    sys.stderr = log_fh
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[logging.StreamHandler(log_fh)],
        force=True,
    )
    logging.captureWarnings(True)
    warnings.simplefilter("default")
    return logging.getLogger(script_name), log_fh


def log_session_info() -> None:
    """Print Python package versions and, once rpy2 has started R, the R session."""
    print("\n== Session info ==", flush=True)
    try:
        import scanpy as sc

        sc.logging.print_header(file=sys.stdout)
        if "rpy2.robjects" in sys.modules:
            import rpy2.robjects as ro

            ro.r("print(utils::sessionInfo())")
    except Exception as exc:  # never mask the script's own error
        print(f"Session info unavailable: {exc}")
    sys.stdout.flush()


def set_seeds(seed: int = 0) -> None:
    """Set Python and NumPy RNG seeds and propagate PYTHONHASHSEED to child processes."""
    os.environ["PYTHONHASHSEED"] = str(seed)
    random.seed(seed)
    try:
        import numpy as np
        np.random.seed(seed)
    except ImportError:
        pass
