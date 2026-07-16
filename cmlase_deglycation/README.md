# CMLase computational companion

This project reconstructs the evidence chain in:

> Trabosh N, Smith J, Hsu MYH, et al. *Reversal of protein chemical aging by enzymatic deglycation*. Nature Communications 17, 5926 (2026). DOI: [10.1038/s41467-026-75141-2](https://doi.org/10.1038/s41467-026-75141-2).

## Start here

Open [`notebooks/cmlase_paper_walkthrough.ipynb`](notebooks/cmlase_paper_walkthrough.ipynb). It moves through the paper as a scientific story:

1. Scaffold discovery and the peptide-access bottleneck.
2. Michaelis-Menten refits.
3. Five stages of directed evolution.
4. Protein-level and 33-site repair.
5. B-factor and sequence-context analyses.
6. Lens, artery, and skin measurements.
7. Clearly labeled synthetic demonstrations for unreleased experimental steps.

The notebook downloads the required public data on its first run and verifies file hashes.

## Installation

```bash
cd cmlase_deglycation
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
jupyter lab notebooks/cmlase_paper_walkthrough.ipynb
```

## Reproduce everything non-interactively

```bash
python3 run_all.py
```

This downloads the released Source Data workbook, supplementary PDF, UniProt P02769 sequence, and PDB 4F5S structure; runs every analysis; writes figures and tidy tables under `results/`; validates key paper-level values; and generates `REPORT.md`.

To execute every notebook code cell non-interactively as a smoke test:

```bash
python3 notebook_smoke_test.py
```

To generate the illustrated PDF report:

```bash
python3 build_pdf_report.py
```

## Analysis map

| File | Data status | Purpose |
|---|---|---|
| `analysis_01_scaffold_discovery.py` | released sequences + synthetic screen | Parses 68 released enzyme sequences and demonstrates the unreleased 44,783-candidate structural screen. |
| `analysis_02_kinetics_and_evolution.py` | measured | Refits Michaelis-Menten curves and CML-BSA initial rates. |
| `analysis_03_protein_repair.py` | measured | Recomputes ELISA repair, 33-site proteomics, B-factor correlation, and sequence-context associations. |
| `analysis_04_tissue_repair.py` | measured + synthetic image demonstration | Recomputes lens, artery, and skin effects and demonstrates H-DAB deconvolution. |
| `analysis_05_synthetic_selection.py` | synthetic | Demonstrates large-library recovery and stability-driven selection hits. |
| `validate_results.py` | validation | Asserts key fits, site counts, correlations, and tissue effects. |
| `notebook_smoke_test.py` | validation | Executes each notebook code cell in order without requiring a browser. |

## Provenance boundaries

Measured analyses use the authors' released Source Data. Synthetic results are stored under `results/synthetic/` and never combined with measured results.

The following raw data were not released in analysis-ready form:

- The per-candidate 44,783-structure screen and PyMOL atom-count results.
- Colony-level library growth and sequencing measurements.
- Original whole-slide histology files and ROI masks.

The paper reports PRIDE accession `PXD070124`. On 2026-07-16 the PRIDE project endpoints still returned that the accession was not in the database, so the companion currently analyzes the released processed proteomics table.
