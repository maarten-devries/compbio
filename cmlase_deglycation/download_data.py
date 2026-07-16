from __future__ import annotations

import argparse
import hashlib
import os
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"

DATASETS = {
    "source_data.xlsx": {
        "url": (
            "https://static-content.springer.com/esm/"
            "art%3A10.1038%2Fs41467-026-75141-2/MediaObjects/"
            "41467_2026_75141_MOESM4_ESM.xlsx"
        ),
        "sha256": "8900fddf30b427a97d6d7fc3d818863547e73175b153a3bf8c788e1706e93a8f",
    },
    "supplementary.pdf": {
        "url": (
            "https://static-content.springer.com/esm/"
            "art%3A10.1038%2Fs41467-026-75141-2/MediaObjects/"
            "41467_2026_75141_MOESM1_ESM.pdf"
        ),
        "sha256": "15fc449b7d4d121736be5f012570bdc95e48fca564a19294e369aecccb52ce1d",
    },
    "P02769.fasta": {
        "url": "https://rest.uniprot.org/uniprotkb/P02769.fasta",
        "sha256": "a42fcd8e4290c9e2be37db7cd97ff45180c1643412834830a6216e65eb5a0db3",
    },
    "4F5S.pdb": {
        "url": "https://files.rcsb.org/download/4F5S.pdb",
        "sha256": "0e31c58d17f4269d3ffdbac4c58da9bd7a68852c5257ed998ec3fea2ab2bb434",
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_one(filename: str, *, force: bool = False) -> Path:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    metadata = DATASETS[filename]
    destination = DATA_DIR / filename

    if destination.exists() and not force:
        if sha256(destination) == metadata["sha256"]:
            print(f"Using cached {destination.name}")
            return destination
        raise RuntimeError(
            f"{destination} exists but its SHA-256 does not match the expected file. "
            "Delete it or rerun with --force."
        )

    temporary = destination.with_suffix(destination.suffix + ".part")
    request = urllib.request.Request(
        metadata["url"],
        headers={"User-Agent": "compbio-cmlase-reproducibility/1.0"},
    )
    print(f"Downloading {filename} ...")
    with urllib.request.urlopen(request, timeout=120) as response:
        temporary.write_bytes(response.read())

    observed = sha256(temporary)
    if observed != metadata["sha256"]:
        temporary.unlink(missing_ok=True)
        raise RuntimeError(
            f"SHA-256 mismatch for {filename}: expected {metadata['sha256']}, "
            f"observed {observed}."
        )
    os.replace(temporary, destination)
    return destination


def ensure_data(*, include_supplement: bool = True, force: bool = False) -> list[Path]:
    names = ["source_data.xlsx", "P02769.fasta", "4F5S.pdb"]
    if include_supplement:
        names.insert(1, "supplementary.pdf")
    return [download_one(name, force=force) for name in names]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download and verify the released CMLase paper data."
    )
    parser.add_argument(
        "--without-supplement",
        action="store_true",
        help="Skip the supplementary PDF; analyses only need the workbook, FASTA, and PDB.",
    )
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    paths = ensure_data(
        include_supplement=not args.without_supplement,
        force=args.force,
    )
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
