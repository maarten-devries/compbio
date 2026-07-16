from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from common import METRICS_PATH, ensure_dirs, write_run_manifest
from download_data import ensure_data


ROOT = Path(__file__).resolve().parent


def run(script: str) -> None:
    print(f"\n=== {script} ===", flush=True)
    subprocess.run([sys.executable, str(ROOT / script)], check=True, cwd=ROOT)


def main() -> None:
    ensure_data()
    ensure_dirs()
    if METRICS_PATH.exists():
        METRICS_PATH.unlink()
    write_run_manifest()
    for script in (
        "analysis_01_scaffold_discovery.py",
        "analysis_02_kinetics_and_evolution.py",
        "analysis_03_protein_repair.py",
        "analysis_04_tissue_repair.py",
        "analysis_05_synthetic_selection.py",
        "validate_results.py",
        "build_markdown_report.py",
    ):
        run(script)
    print("\nAll analyses completed. See results/ and REPORT.md.")


if __name__ == "__main__":
    main()
