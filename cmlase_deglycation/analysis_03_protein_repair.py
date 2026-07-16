# %% Imports and setup
from __future__ import annotations

from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import spearmanr

from common import (
    BSA_PDB_PATH,
    TABLE_DIR,
    add_panel_label,
    bootstrap_ratio_reduction,
    ensure_dirs,
    load_bsa_sequence,
    load_sheet,
    permutation_spearman,
    save_figure,
    set_plot_style,
    update_metrics,
)


HYDROPATHY = {
    "I": 4.5,
    "V": 4.2,
    "L": 3.8,
    "F": 2.8,
    "C": 2.5,
    "M": 1.9,
    "A": 1.8,
    "G": -0.4,
    "T": -0.7,
    "S": -0.8,
    "W": -0.9,
    "Y": -1.3,
    "P": -1.6,
    "H": -3.2,
    "E": -3.5,
    "Q": -3.5,
    "D": -3.5,
    "N": -3.5,
    "K": -3.9,
    "R": -4.5,
}
BULKY_HYDROPHOBIC = set("FWLVIY")


def parse_elisa_panel() -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = load_sheet("Figure 3A")
    records = []
    summary = []
    for row in range(1, len(raw)):
        protein = str(raw.iloc[row, 0])
        control = pd.to_numeric(raw.iloc[row, 1:5], errors="coerce").to_numpy(
            dtype=float
        )
        active = pd.to_numeric(raw.iloc[row, 5:9], errors="coerce").to_numpy(
            dtype=float
        )
        for condition, values in (("CeGO-763", control), ("CMLase", active)):
            for replicate, value in enumerate(values, start=1):
                records.append(
                    {
                        "protein": protein,
                        "condition": condition,
                        "replicate": replicate,
                        "absorbance_370nm": value,
                    }
                )
        estimate, lo, hi = bootstrap_ratio_reduction(control, active)
        summary.append(
            {
                "protein": protein,
                "control_mean": control.mean(),
                "control_sd": control.std(ddof=1),
                "cmlase_mean": active.mean(),
                "cmlase_sd": active.std(ddof=1),
                "repair_fraction": estimate,
                "repair_ci_low": lo,
                "repair_ci_high": hi,
            }
        )
    return pd.DataFrame(records), pd.DataFrame(summary)


def parse_site_proteomics() -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = load_sheet("Figure 3B")
    records = []
    summary = []
    for row in range(1, len(raw)):
        site = int(raw.iloc[row, 0])
        active = pd.to_numeric(raw.iloc[row, 1:4], errors="coerce").to_numpy(
            dtype=float
        )
        control = pd.to_numeric(raw.iloc[row, 4:7], errors="coerce").to_numpy(
            dtype=float
        )
        for condition, values in (("CMLase", active), ("CeGO-763", control)):
            for replicate, value in enumerate(values, start=1):
                records.append(
                    {
                        "site_mature_bsa": site,
                        "condition": condition,
                        "replicate": replicate,
                        "percent_modified": value,
                    }
                )
        raw_repair = 1.0 - active.mean() / control.mean() if control.mean() else 0.0
        summary.append(
            {
                "site_mature_bsa": site,
                "cmlase_mean_percent_modified": active.mean(),
                "control_mean_percent_modified": control.mean(),
                "ratio_of_means_repair_fraction_unclipped": raw_repair,
                "ratio_of_means_repair_fraction": float(np.clip(raw_repair, 0, 1)),
                "mean_lower_after_cmlase": bool(active.mean() < control.mean()),
            }
        )
    summary_frame = pd.DataFrame(summary)
    released_repair = load_sheet("Figure 3C").iloc[1:, :2].copy()
    released_repair.columns = ["site_mature_bsa", "released_repair_fraction"]
    released_repair = released_repair.apply(pd.to_numeric, errors="coerce").dropna()
    released_repair["site_mature_bsa"] = released_repair["site_mature_bsa"].astype(int)
    summary_frame = summary_frame.merge(
        released_repair, on="site_mature_bsa", how="left"
    )
    return pd.DataFrame(records), summary_frame


def parse_bfactor_source() -> pd.DataFrame:
    raw = load_sheet("Supplementary Figure 3-4")
    frame = raw.iloc[1:34, :3].copy()
    frame.columns = ["site_uniprot", "released_bfactor", "repair_percent"]
    frame = frame.apply(pd.to_numeric, errors="coerce").dropna()
    frame["site_uniprot"] = frame["site_uniprot"].astype(int)
    frame["site_mature_bsa"] = frame["site_uniprot"] - 24
    frame["repair_fraction"] = frame["repair_percent"] / 100.0
    return frame


def pdb_mean_bfactors() -> dict[int, float]:
    values: dict[int, list[float]] = defaultdict(list)
    for line in BSA_PDB_PATH.read_text().splitlines():
        if line.startswith("ATOM"):
            residue = int(line[22:26])
            bfactor = float(line[60:66])
            values[residue].append(bfactor)
    return {residue: float(np.mean(items)) for residue, items in values.items()}


def add_sequence_features(frame: pd.DataFrame) -> pd.DataFrame:
    sequence = load_bsa_sequence()
    features = []
    for row in frame.itertuples():
        position = int(row.site_uniprot)
        center = position - 1
        left = max(0, center - 5)
        right = min(len(sequence), center + 6)
        window = sequence[left:right]
        flanks = window[: center - left] + window[center - left + 1 :]
        downstream = sequence[center + 1 : min(len(sequence), center + 6)]
        features.append(
            {
                "site_uniprot": position,
                "sequence_window_pm5": window,
                "center_residue": sequence[center],
                "cysteine_count_pm5": flanks.count("C"),
                "mean_hydropathy_pm5": float(
                    np.mean([HYDROPATHY[aa] for aa in flanks])
                ),
                "downstream_bulky_hydrophobic_fraction": (
                    sum(aa in BULKY_HYDROPHOBIC for aa in downstream)
                    / max(len(downstream), 1)
                ),
            }
        )
    return frame.merge(pd.DataFrame(features), on="site_uniprot", how="left")


def main() -> None:
    ensure_dirs()
    set_plot_style()

    elisa_raw, elisa_summary = parse_elisa_panel()
    elisa_raw.to_csv(TABLE_DIR / "protein_panel_elisa_replicates.csv", index=False)
    elisa_summary.to_csv(TABLE_DIR / "protein_panel_elisa_summary.csv", index=False)

    site_raw, site_summary = parse_site_proteomics()
    site_raw.to_csv(TABLE_DIR / "bsa_site_proteomics_replicates.csv", index=False)
    site_summary.to_csv(TABLE_DIR / "bsa_site_repair_summary.csv", index=False)

    bfactor = parse_bfactor_source()
    pdb_bfactors = pdb_mean_bfactors()
    bfactor["pdb_mean_all_atom_bfactor"] = bfactor["site_mature_bsa"].map(pdb_bfactors)
    bfactor = add_sequence_features(bfactor)
    bfactor.to_csv(TABLE_DIR / "bsa_structural_sequence_features.csv", index=False)

    released_spearman = spearmanr(
        bfactor["released_bfactor"], bfactor["repair_percent"]
    )
    permutation_r, permutation_p = permutation_spearman(
        bfactor["released_bfactor"], bfactor["repair_percent"]
    )
    pdb_consistency = bfactor.dropna(subset=["pdb_mean_all_atom_bfactor"])
    pdb_r = float(
        np.corrcoef(
            pdb_consistency["released_bfactor"],
            pdb_consistency["pdb_mean_all_atom_bfactor"],
        )[0, 1]
    )

    exploratory = {}
    for feature in (
        "cysteine_count_pm5",
        "mean_hydropathy_pm5",
        "downstream_bulky_hydrophobic_fraction",
    ):
        stat = spearmanr(bfactor[feature], bfactor["repair_percent"])
        exploratory[feature] = {
            "spearman_r": float(stat.statistic),
            "p_value": float(stat.pvalue),
        }

    predictors = bfactor[
        [
            "released_bfactor",
            "cysteine_count_pm5",
            "mean_hydropathy_pm5",
            "downstream_bulky_hydrophobic_fraction",
        ]
    ].copy()
    predictors = (predictors - predictors.mean()) / predictors.std(ddof=0)
    model = sm.OLS(
        bfactor["repair_fraction"].to_numpy(dtype=float),
        sm.add_constant(predictors),
    ).fit(cov_type="HC3")
    model_table = pd.DataFrame(
        {
            "term": model.params.index,
            "coefficient": model.params.values,
            "robust_se": model.bse.values,
            "p_value": model.pvalues.values,
        }
    )
    model_table.to_csv(TABLE_DIR / "exploratory_site_context_model.csv", index=False)

    # Main protein-repair figure.
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.8))
    ax = axes[0, 0]
    x = np.arange(len(elisa_summary))
    width = 0.36
    ax.bar(
        x - width / 2,
        elisa_summary["control_mean"],
        width,
        yerr=elisa_summary["control_sd"],
        capsize=2,
        facecolor="white",
        edgecolor="#111827",
        label="Inactive CeGO-763",
    )
    ax.bar(
        x + width / 2,
        elisa_summary["cmlase_mean"],
        width,
        yerr=elisa_summary["cmlase_sd"],
        capsize=2,
        color="#6B7280",
        label="CMLase",
    )
    ax.set_xticks(x, elisa_summary["protein"], rotation=30, ha="right")
    ax.set(
        ylabel="Absorbance at 370 nm",
        title="CMLase lowers antibody-detectable CML across proteins",
    )
    ax.legend(frameon=False)
    add_panel_label(ax, "A")

    ax = axes[0, 1]
    max_value = max(
        site_summary["control_mean_percent_modified"].max(),
        site_summary["cmlase_mean_percent_modified"].max(),
    )
    scatter = ax.scatter(
        site_summary["control_mean_percent_modified"],
        site_summary["cmlase_mean_percent_modified"],
        c=site_summary["released_repair_fraction"],
        cmap="plasma",
        vmin=0,
        vmax=1,
        s=45,
        edgecolor="white",
        linewidth=0.5,
    )
    ax.plot([0, max_value], [0, max_value], linestyle="--", color="#64748B")
    ax.set(
        xlabel="Percent modified: inactive control",
        ylabel="Percent modified: CMLase",
        title="Most sites move below the no-change line",
    )
    fig.colorbar(scatter, ax=ax, label="Repair fraction")
    add_panel_label(ax, "B")

    ax = axes[1, 0]
    ranked = site_summary.sort_values("released_repair_fraction", ascending=False)
    ax.bar(
        np.arange(len(ranked)),
        100 * ranked["released_repair_fraction"],
        color=np.where(
            ranked["released_repair_fraction"] >= 0.5, "#DC2626", "#94A3B8"
        ),
    )
    ax.axhline(50, color="#111827", linestyle="--", linewidth=1)
    ax.set_xticks(
        np.arange(len(ranked)),
        [f"K{x}" for x in ranked["site_mature_bsa"]],
        rotation=90,
        fontsize=7,
    )
    ax.set(
        ylabel="Repair (%)",
        title="Site-resolved repair is broad but strongly heterogeneous",
    )
    add_panel_label(ax, "C")

    ax = axes[1, 1]
    point_color = bfactor["downstream_bulky_hydrophobic_fraction"]
    scatter = ax.scatter(
        bfactor["released_bfactor"],
        bfactor["repair_percent"],
        c=point_color,
        cmap="viridis_r",
        s=50 + 18 * bfactor["cysteine_count_pm5"],
        edgecolor="white",
        linewidth=0.5,
    )
    z = np.polyfit(bfactor["released_bfactor"], bfactor["repair_percent"], 1)
    x_grid = np.linspace(
        bfactor["released_bfactor"].min(),
        bfactor["released_bfactor"].max(),
        100,
    )
    ax.plot(x_grid, np.polyval(z, x_grid), color="#111827", linewidth=1.3)
    ax.set(
        xlabel="Released B-factor",
        ylabel="Repair (%)",
        title=f"Weak flexibility association: Spearman r={released_spearman.statistic:.2f}",
    )
    fig.colorbar(
        scatter,
        ax=ax,
        label="Downstream bulky-hydrophobic fraction",
    )
    add_panel_label(ax, "D")

    fig.suptitle(
        "Protein-level and site-resolved reversal of CML",
        fontsize=14,
        fontweight="bold",
    )
    save_figure(fig, "03_protein_and_site_repair.png")

    # Exploratory sequence-context figure.
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    for ax, feature, title in (
        (
            axes[0],
            "cysteine_count_pm5",
            "Neighboring cysteines",
        ),
        (
            axes[1],
            "mean_hydropathy_pm5",
            "Mean local hydropathy",
        ),
        (
            axes[2],
            "downstream_bulky_hydrophobic_fraction",
            "Bulky hydrophobics after CML-K",
        ),
    ):
        ax.scatter(bfactor[feature], bfactor["repair_percent"], color="#2563EB", s=42)
        if bfactor[feature].nunique() > 2:
            z = np.polyfit(bfactor[feature], bfactor["repair_percent"], 1)
            grid = np.linspace(bfactor[feature].min(), bfactor[feature].max(), 100)
            ax.plot(grid, np.polyval(z, grid), color="#111827")
        stat = exploratory[feature]
        ax.set(
            xlabel=title,
            ylabel="Repair (%)",
            title=f"Spearman r={stat['spearman_r']:.2f}, p={stat['p_value']:.3f}",
        )
    fig.suptitle(
        "Exploratory sequence-context tests using UniProt P02769 (not preregistered)",
        fontsize=13,
        fontweight="bold",
    )
    save_figure(fig, "03_sequence_context_extension.png")

    reductions = elisa_summary.set_index("protein")["repair_fraction"].to_dict()
    lower_mean_sites = int(site_summary["mean_lower_after_cmlase"].sum())
    repaired_sites = int((site_summary["released_repair_fraction"] >= 0.05).sum())
    sites_over_50 = int((site_summary["released_repair_fraction"] > 0.5).sum())
    sites_over_90 = int((site_summary["released_repair_fraction"] > 0.9).sum())
    resistant_sites = site_summary.loc[
        site_summary["released_repair_fraction"] < 0.05, "site_mature_bsa"
    ].astype(int).tolist()
    update_metrics(
        "protein_repair",
        {
            "protein_elisa_repair_fraction": reductions,
            "sites_total": len(site_summary),
            "sites_with_lower_mean_cml_after_cmlase": lower_mean_sites,
            "sites_considered_repaired_ge5_percent": repaired_sites,
            "sites_repair_gt_50_percent": sites_over_50,
            "sites_repair_gt_90_percent": sites_over_90,
            "sites_repair_lt_5_percent": resistant_sites,
            "released_bfactor_spearman_r": released_spearman.statistic,
            "released_bfactor_spearman_p": released_spearman.pvalue,
            "released_bfactor_permutation_r": permutation_r,
            "released_bfactor_permutation_p": permutation_p,
            "released_vs_pdb_recomputed_bfactor_correlation": pdb_r,
            "exploratory_sequence_feature_correlations": exploratory,
            "interpretation": (
                "Repair is broad but site-specific. Flexibility is weakly associated "
                "with repair and is not sufficient; sequence environment and steric "
                "access likely contribute."
            ),
        },
    )


if __name__ == "__main__":
    main()
