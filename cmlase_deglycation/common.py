from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Any, Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIGURE_DIR = RESULTS_DIR / "figures"
TABLE_DIR = RESULTS_DIR / "tables"
SYNTHETIC_DIR = RESULTS_DIR / "synthetic"
METRICS_PATH = RESULTS_DIR / "metrics.json"

SOURCE_DATA_PATH = DATA_DIR / "source_data.xlsx"
SUPPLEMENT_PATH = DATA_DIR / "supplementary.pdf"
BSA_FASTA_PATH = DATA_DIR / "P02769.fasta"
BSA_PDB_PATH = DATA_DIR / "4F5S.pdb"

PAPER_URL = "https://www.nature.com/articles/s41467-026-75141-2"
SOURCE_DATA_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-026-75141-2/MediaObjects/"
    "41467_2026_75141_MOESM4_ESM.xlsx"
)
SUPPLEMENT_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-026-75141-2/MediaObjects/"
    "41467_2026_75141_MOESM1_ESM.pdf"
)
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/P02769.fasta"
PDB_URL = "https://files.rcsb.org/download/4F5S.pdb"
PRIDE_ACCESSION = "PXD070124"


def ensure_dirs() -> None:
    for path in (DATA_DIR, RESULTS_DIR, FIGURE_DIR, TABLE_DIR, SYNTHETIC_DIR):
        path.mkdir(parents=True, exist_ok=True)


def set_plot_style() -> None:
    plt.style.use("seaborn-v0_8-whitegrid")
    plt.rcParams.update(
        {
            "figure.dpi": 130,
            "savefig.dpi": 180,
            "font.size": 9.5,
            "axes.titlesize": 11,
            "axes.labelsize": 9.5,
            "legend.fontsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def load_sheet(name: str) -> pd.DataFrame:
    if not SOURCE_DATA_PATH.exists():
        raise FileNotFoundError(
            f"Missing {SOURCE_DATA_PATH}. Run run_all.py after placing the "
            "Nature Source Data workbook in data/source_data.xlsx."
        )
    return pd.read_excel(SOURCE_DATA_PATH, sheet_name=name, header=None)


def load_bsa_sequence() -> str:
    lines = [
        line.strip()
        for line in BSA_FASTA_PATH.read_text().splitlines()
        if line and not line.startswith(">")
    ]
    return "".join(lines)


def save_figure(fig: plt.Figure, name: str) -> Path:
    ensure_dirs()
    path = FIGURE_DIR / name
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path


def json_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, float):
        return None if not math.isfinite(value) else value
    return value


def update_metrics(section: str, payload: dict[str, Any]) -> None:
    ensure_dirs()
    if METRICS_PATH.exists():
        metrics = json.loads(METRICS_PATH.read_text())
    else:
        metrics = {}
    metrics[section] = json_safe(payload)
    METRICS_PATH.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")


def bootstrap_ratio_reduction(
    control: Iterable[float],
    treated: Iterable[float],
    *,
    n_boot: int = 20_000,
    seed: int = 20260716,
) -> tuple[float, float, float]:
    """Return 1 - mean(treated)/mean(control), with percentile bootstrap CI."""
    c = np.asarray(list(control), dtype=float)
    t = np.asarray(list(treated), dtype=float)
    estimate = 1.0 - t.mean() / c.mean()
    rng = np.random.default_rng(seed)
    c_idx = rng.integers(0, len(c), size=(n_boot, len(c)))
    t_idx = rng.integers(0, len(t), size=(n_boot, len(t)))
    boot = 1.0 - t[t_idx].mean(axis=1) / c[c_idx].mean(axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return float(estimate), float(lo), float(hi)


def permutation_spearman(
    x: Iterable[float],
    y: Iterable[float],
    *,
    n_perm: int = 20_000,
    seed: int = 20260716,
) -> tuple[float, float]:
    from scipy.stats import spearmanr

    x_arr = np.asarray(list(x), dtype=float)
    y_arr = np.asarray(list(y), dtype=float)
    observed = float(spearmanr(x_arr, y_arr).statistic)
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(n_perm):
        permuted = rng.permutation(y_arr)
        stat = float(spearmanr(x_arr, permuted).statistic)
        exceed += abs(stat) >= abs(observed)
    p_value = (exceed + 1) / (n_perm + 1)
    return observed, float(p_value)


def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.12,
        1.05,
        label,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        va="top",
    )


def write_run_manifest() -> None:
    import hashlib
    import platform
    import sys

    ensure_dirs()
    inputs = {}
    for path in (SOURCE_DATA_PATH, SUPPLEMENT_PATH, BSA_FASTA_PATH, BSA_PDB_PATH):
        if path.exists():
            inputs[path.name] = {
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "bytes": path.stat().st_size,
            }
    manifest = {
        "paper": {
            "title": "Reversal of protein chemical aging by enzymatic deglycation",
            "doi": "10.1038/s41467-026-75141-2",
            "url": PAPER_URL,
            "source_data_url": SOURCE_DATA_URL,
            "supplement_url": SUPPLEMENT_URL,
            "pride_accession": PRIDE_ACCESSION,
        },
        "runtime": {
            "python": sys.version,
            "platform": platform.platform(),
            "seed": 20260716,
        },
        "inputs": inputs,
        "labels": {
            "measured": "Directly derived from released Source Data or reference files.",
            "synthetic": "Generated mock data used only where experimental raw data were not released.",
        },
    }
    (RESULTS_DIR / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
