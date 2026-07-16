from __future__ import annotations

import json
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parent
NOTEBOOK = ROOT / "notebooks" / "cmlase_paper_walkthrough.ipynb"


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    notebook = json.loads(NOTEBOOK.read_text())
    namespace = {"__name__": "__notebook_smoke_test__"}

    original_cwd = Path.cwd()
    try:
        os.chdir(ROOT / "notebooks")
        for index, cell in enumerate(notebook["cells"], start=1):
            if cell["cell_type"] != "code":
                continue
            source = "".join(cell["source"])
            print(f"Executing notebook cell {index}")
            exec(
                compile(source, f"{NOTEBOOK.name}:cell-{index}", "exec"),
                namespace,
            )
    finally:
        os.chdir(original_cwd)

    print(f"Notebook smoke test passed: {NOTEBOOK}")


if __name__ == "__main__":
    main()
