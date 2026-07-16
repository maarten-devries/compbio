# %% Imports and setup
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import linregress

from common import (
    TABLE_DIR,
    add_panel_label,
    ensure_dirs,
    load_sheet,
    save_figure,
    set_plot_style,
    update_metrics,
)


VARIANTS = [
    "WT CrGO",
    "CrGO-764",
    "CrGO-785",
    "CrGO-794",
    "CrGO-865",
    "CrGO-897",
]
COLORS = {
    "BsGO": "#F97316",
    "Bs1GO": "#DC2626",
    "CrGO": "#2563EB",
    "WT CrGO": "#A3C77A",
    "CrGO-764": "#D8A15D",
    "CrGO-785": "#E08B69",
    "CrGO-794": "#E57373",
    "CrGO-865": "#C86DD7",
    "CrGO-897": "#7C6FD0",
}


def michaelis_menten(substrate: np.ndarray, vmax: float, km: float) -> np.ndarray:
    return vmax * substrate / (km + substrate)


def parse_kinetic_sheet(sheet: str, substrate_name: str) -> pd.DataFrame:
    raw = load_sheet(sheet)
    substrate = pd.to_numeric(raw.iloc[1:, 0], errors="coerce").to_numpy(dtype=float)
    records = []
    for start in (1, 4, 7):
        enzyme = str(raw.iloc[0, start])
        for replicate, column in enumerate(range(start, start + 3), start=1):
            velocity = pd.to_numeric(raw.iloc[1:, column], errors="coerce").to_numpy(
                dtype=float
            )
            for concentration, value in zip(substrate, velocity):
                if np.isfinite(value):
                    records.append(
                        {
                            "substrate": substrate_name,
                            "concentration_mM": concentration,
                            "enzyme": enzyme,
                            "replicate": replicate,
                            "velocity_uM_per_s": value,
                        }
                    )
    return pd.DataFrame(records)


def fit_mm(frame: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for enzyme, group in frame.groupby("enzyme", sort=False):
        x = group["concentration_mM"].to_numpy(dtype=float)
        y = group["velocity_uM_per_s"].to_numpy(dtype=float)
        if np.allclose(y, 0):
            rows.append(
                {
                    "enzyme": enzyme,
                    "vmax_uM_per_s": 0.0,
                    "km_mM": np.nan,
                    "vmax_se": np.nan,
                    "km_se": np.nan,
                }
            )
            continue
        initial = [max(y.max(), 1e-8), np.median(np.unique(x))]
        params, covariance = curve_fit(
            michaelis_menten,
            x,
            y,
            p0=initial,
            bounds=(0, np.inf),
            maxfev=100_000,
        )
        errors = np.sqrt(np.diag(covariance))
        rows.append(
            {
                "enzyme": enzyme,
                "vmax_uM_per_s": params[0],
                "km_mM": params[1],
                "vmax_se": errors[0],
                "km_se": errors[1],
            }
        )
    return pd.DataFrame(rows)


def parse_evolution_timecourse() -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = load_sheet("Figure 2E")
    time = pd.to_numeric(raw.iloc[2:27, 0], errors="coerce").to_numpy(dtype=float)
    records = []
    for index, start in enumerate((1, 4, 7, 10, 13, 16)):
        variant = str(raw.iloc[1, start])
        if variant == "WT CrGO":
            variant = "WT CrGO"
        for replicate, column in enumerate(range(start, start + 3), start=1):
            values = pd.to_numeric(
                raw.iloc[2:27, column], errors="coerce"
            ).to_numpy(dtype=float)
            for t, value in zip(time, values):
                records.append(
                    {
                        "variant": variant,
                        "generation": index + 1,
                        "replicate": replicate,
                        "time_h": t,
                        "h2o2_uM": value,
                    }
                )
    timecourse = pd.DataFrame(records)

    provided = raw.iloc[30:36, :4].copy()
    provided.columns = ["variant", "provided_mean", "provided_sd", "n"]
    provided["generation"] = np.arange(1, len(provided) + 1)
    for column in ("provided_mean", "provided_sd", "n"):
        provided[column] = pd.to_numeric(provided[column], errors="coerce")

    refits = []
    for (variant, replicate), group in timecourse.groupby(["variant", "replicate"]):
        early = group.loc[group["time_h"] <= 1.0]
        slope = linregress(early["time_h"], early["h2o2_uM"]).slope
        refits.append(
            {"variant": variant, "replicate": replicate, "refit_slope_uM_per_h": slope}
        )
    refit_frame = pd.DataFrame(refits)
    refit_summary = (
        refit_frame.groupby("variant")["refit_slope_uM_per_h"]
        .agg(refit_mean="mean", refit_sd="std")
        .reset_index()
    )
    velocities = provided.merge(refit_summary, on="variant", how="left")
    return timecourse, velocities


def main() -> None:
    ensure_dirs()
    set_plot_style()

    free_cml = parse_kinetic_sheet("Figure 1D", "Free CML")
    peptide = parse_kinetic_sheet("Figure 1E", "AA-CML-AA")
    kinetics = pd.concat([free_cml, peptide], ignore_index=True)
    kinetics.to_csv(TABLE_DIR / "kinetics_replicates.csv", index=False)

    fit_free = fit_mm(free_cml).assign(substrate="Free CML")
    fit_peptide = fit_mm(peptide).assign(substrate="AA-CML-AA")
    fits = pd.concat([fit_free, fit_peptide], ignore_index=True)

    published = pd.DataFrame(
        [
            ["BsGO", "Free CML", 8.2, 0.071],
            ["Bs1GO", "Free CML", 2.6, 0.012],
            ["CrGO", "Free CML", 1.7, 0.013],
            ["CrGO", "AA-CML-AA", 0.64, 0.00075],
        ],
        columns=["enzyme", "substrate", "published_km_mM", "published_kcat_per_s"],
    )
    fits = fits.merge(published, on=["enzyme", "substrate"], how="left")
    fits.to_csv(TABLE_DIR / "michaelis_menten_refits.csv", index=False)

    timecourse, velocities = parse_evolution_timecourse()
    timecourse.to_csv(TABLE_DIR / "cml_bsa_timecourse.csv", index=False)
    velocities.to_csv(TABLE_DIR / "cml_bsa_initial_velocity_refits.csv", index=False)

    generation = load_sheet("Supplementary Figure 2-4")
    generation.columns = generation.iloc[0]
    generation = generation.iloc[1:].reset_index(drop=True)
    generation = generation.apply(pd.to_numeric, errors="coerce")
    generation["Variant"] = VARIANTS
    generation.to_csv(TABLE_DIR / "evolution_activity_summary.csv", index=False)

    mutation_map = pd.DataFrame(
        [
            ["WT CrGO", "Starting scaffold", "", ""],
            ["CrGO-764", "Error-prone PCR", "A35T P87S V129A R141C M194I F195C G243R", ""],
            ["CrGO-785", "Loop reduction", "H49W; delete A50-E51", ""],
            [
                "CrGO-794",
                "Active-site library",
                "A59G A196S Q212K",
                "Main text uses A61G A198S Q214K; numbering shifts after deletion.",
            ],
            ["CrGO-865", "Stability combination", "L83I S85T", ""],
            ["CrGO-897", "Peptide selection", "E80Q H226A H230R", ""],
        ],
        columns=["variant", "library_logic", "supplement_numbering", "numbering_note"],
    )
    mutation_map.to_csv(TABLE_DIR / "directed_evolution_mutation_map.csv", index=False)

    # Plot kinetics and evolution.
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.5))
    for ax, data, fit_data, title in (
        (axes[0, 0], free_cml, fit_free, "Free CML kinetics"),
        (axes[0, 1], peptide, fit_peptide, "Peptidyl-CML kinetics"),
    ):
        for enzyme, group in data.groupby("enzyme", sort=False):
            summary = (
                group.groupby("concentration_mM")["velocity_uM_per_s"]
                .agg(["mean", "std"])
                .reset_index()
            )
            ax.errorbar(
                summary["concentration_mM"],
                summary["mean"],
                yerr=summary["std"],
                fmt="o",
                capsize=2,
                color=COLORS[enzyme],
                label=enzyme,
            )
            params = fit_data.loc[fit_data["enzyme"] == enzyme].iloc[0]
            if params["vmax_uM_per_s"] > 0 and np.isfinite(params["km_mM"]):
                x_grid = np.linspace(0, data["concentration_mM"].max(), 250)
                ax.plot(
                    x_grid,
                    michaelis_menten(
                        x_grid, params["vmax_uM_per_s"], params["km_mM"]
                    ),
                    color=COLORS[enzyme],
                    linewidth=1.8,
                )
        ax.set(
            xlabel="Substrate concentration (mM)",
            ylabel="Velocity (uM/s)",
            title=title,
        )
        ax.legend(frameon=False)
    add_panel_label(axes[0, 0], "A")
    add_panel_label(axes[0, 1], "B")

    ax = axes[1, 0]
    for variant, group in timecourse.groupby("variant", sort=False):
        summary = (
            group.groupby("time_h")["h2o2_uM"].agg(["mean", "std"]).reset_index()
        )
        ax.plot(
            summary["time_h"],
            summary["mean"],
            color=COLORS[variant],
            linewidth=1.8,
            label=variant,
        )
        ax.fill_between(
            summary["time_h"],
            summary["mean"] - summary["std"],
            summary["mean"] + summary["std"],
            color=COLORS[variant],
            alpha=0.12,
            linewidth=0,
        )
    ax.set(
        xlabel="Time (h)",
        ylabel="H2O2 produced (uM)",
        title="Protein activity emerged across evolution",
    )
    ax.legend(frameon=False, ncol=2)
    add_panel_label(ax, "C")

    ax = axes[1, 1]
    ax.errorbar(
        velocities["generation"],
        velocities["provided_mean"],
        yerr=velocities["provided_sd"],
        color="#111827",
        marker="o",
        capsize=3,
        linewidth=1.5,
        label="Source Data velocity",
    )
    ax.plot(
        velocities["generation"],
        velocities["refit_mean"],
        color="#2563EB",
        marker="s",
        linestyle="--",
        label="Refit from first hour",
    )
    ax.set_xticks(velocities["generation"], VARIANTS, rotation=35, ha="right")
    ax.set(
        ylabel="Initial velocity (uM/h)",
        title="Independent refit of the first-hour slopes",
    )
    ax.legend(frameon=False)
    add_panel_label(ax, "D")

    fig.suptitle(
        "Kinetic and directed-evolution reconstruction",
        fontsize=14,
        fontweight="bold",
    )
    save_figure(fig, "02_kinetics_and_evolution.png")

    # Cross-substrate trajectory: normalized to WT CrGO.
    fig, ax = plt.subplots(figsize=(9.2, 5.3))
    for column, color in (
        ("Free CML", "#F59E0B"),
        ("Small Peptide", "#2563EB"),
        ("Large Peptide", "#7C3AED"),
        ("Protein", "#DC2626"),
    ):
        normalized = generation[column] / generation[column].iloc[0]
        ax.plot(
            generation["Generation"],
            normalized,
            marker="o",
            linewidth=2,
            color=color,
            label=column,
        )
    ax.set_yscale("log")
    ax.set_xticks(generation["Generation"], VARIANTS, rotation=30, ha="right")
    ax.set(
        ylabel="Fold activity vs WT CrGO (log scale)",
        title="Evolution on free and peptide substrates transferred to protein activity",
    )
    ax.legend(frameon=False, ncol=2)
    save_figure(fig, "02_evolution_cross_substrate_transfer.png")

    protein_fold = float(
        generation["Protein"].iloc[-1] / generation["Protein"].iloc[0]
    )
    small_peptide_fold_final = float(
        generation["Small Peptide"].iloc[-1]
        / generation["Small Peptide"].iloc[0]
    )
    small_peptide_fold_peak = float(
        generation["Small Peptide"].max()
        / generation["Small Peptide"].iloc[0]
    )
    initial_velocity_fold_764_to_897 = float(
        velocities.loc[velocities["variant"] == "CrGO-897", "provided_mean"].iloc[0]
        / velocities.loc[velocities["variant"] == "CrGO-764", "provided_mean"].iloc[0]
    )
    refit_agreement_r = float(
        np.corrcoef(velocities["provided_mean"], velocities["refit_mean"])[0, 1]
    )
    update_metrics(
        "kinetics_and_evolution",
        {
            "michaelis_menten_refits": fits.to_dict(orient="records"),
            "protein_activity_fold_wt_to_final": protein_fold,
            "small_peptide_efficiency_fold_wt_to_final": small_peptide_fold_final,
            "small_peptide_efficiency_peak_fold_vs_wt": small_peptide_fold_peak,
            "cml_bsa_velocity_fold_crgo764_to_crgo897": initial_velocity_fold_764_to_897,
            "source_vs_refit_velocity_correlation": refit_agreement_r,
            "numbering_discrepancy": (
                "Supplementary Table 2 lists A59G/A196S/Q212K for CrGO-794, "
                "whereas the main text lists A61G/A198S/Q214K. This is consistent "
                "with alternative numbering before/after the two-residue deletion."
            ),
        },
    )


if __name__ == "__main__":
    main()
