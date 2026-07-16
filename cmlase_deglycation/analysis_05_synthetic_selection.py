# %% Imports and setup
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import (
    SYNTHETIC_DIR,
    add_panel_label,
    ensure_dirs,
    save_figure,
    set_plot_style,
    update_metrics,
)


SEED = 20260716


def probability_at_least_one(library_size: np.ndarray, beneficial_rate: float) -> np.ndarray:
    return 1.0 - np.exp(library_size * np.log1p(-beneficial_rate))


def simulate_variant_library(n: int = 500_000) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    class_draw = rng.random(n)
    catalytic_gain = np.empty(n)
    catalytic_gain[class_draw < 0.992] = rng.normal(
        -0.35, 0.45, size=(class_draw < 0.992).sum()
    )
    middle = (class_draw >= 0.992) & (class_draw < 0.9995)
    catalytic_gain[middle] = rng.normal(0.8, 0.35, size=middle.sum())
    rare = class_draw >= 0.9995
    catalytic_gain[rare] = rng.normal(2.0, 0.45, size=rare.sum())

    stability_gain = rng.normal(0, 0.75, n)
    peptide_accessibility = rng.normal(0, 0.55, n) + 0.25 * catalytic_gain
    measurement_noise = rng.normal(0, 0.35, n)
    growth_score = (
        1.05 * catalytic_gain
        + 0.75 * stability_gain
        + 0.20 * peptide_accessibility
        + measurement_noise
    )
    selected_threshold = np.quantile(growth_score, 0.9996)
    selected = growth_score >= selected_threshold
    frame = pd.DataFrame(
        {
            "variant_id": np.arange(n),
            "catalytic_gain_log": catalytic_gain,
            "stability_gain_log": stability_gain,
            "peptide_accessibility_gain": peptide_accessibility,
            "growth_selection_score": growth_score,
            "selected": selected,
            "synthetic": True,
        }
    )
    frame["activity_driven_hit"] = frame["selected"] & (
        frame["catalytic_gain_log"] >= 1.0
    )
    frame["stability_driven_false_positive"] = frame["selected"] & (
        frame["catalytic_gain_log"] < 0.3
    )
    return frame


def simulate_growth_circuit() -> pd.DataFrame:
    """
    Mechanistic mock-up using published peptide Km/kcat values.

    Absolute growth parameters and periplasmic enzyme concentration are assumed,
    so these are qualitative curves rather than predictions of colony size.
    """
    conditions = {
        "No IPTG": {"kcat": 0.0, "km": 0.64, "enzyme_uM": 0.0},
        "WT CrGO": {"kcat": 7.5e-4, "km": 0.64, "enzyme_uM": 0.8},
        "CMLase (CrGO-897)": {"kcat": 5.3e-3, "km": 0.51, "enzyme_uM": 0.8},
    }
    substrate_mM = 0.5
    time_h = np.linspace(0, 7 * 24, 337)
    dt = time_h[1] - time_h[0]
    records = []
    for condition, pars in conditions.items():
        velocity_uM_s = (
            pars["enzyme_uM"]
            * pars["kcat"]
            * substrate_mM
            / (pars["km"] + substrate_mM)
        )
        velocity_uM_h = 3600 * velocity_uM_s
        biomass = 0.002
        carrying_capacity = 1.0
        for t in time_h:
            lysine_uM = velocity_uM_h * t
            growth_rate_h = 0.055 * lysine_uM / (18.0 + lysine_uM)
            biomass += (
                growth_rate_h
                * biomass
                * (1 - biomass / carrying_capacity)
                * dt
            )
            records.append(
                {
                    "condition": condition,
                    "time_h": t,
                    "released_lysine_uM": lysine_uM,
                    "relative_biomass": biomass,
                    "synthetic": True,
                }
            )
    return pd.DataFrame(records)


def main() -> None:
    ensure_dirs()
    set_plot_style()

    library = simulate_variant_library()
    selected = library.loc[library["selected"]].copy()
    # Store an audit-friendly sample; the deterministic script regenerates all 500k rows.
    sampled_library = pd.concat(
        [
            selected,
            library.loc[~library["selected"]].sample(
                49_800, random_state=SEED
            ),
        ],
        ignore_index=True,
    )
    sampled_library.to_csv(
        SYNTHETIC_DIR / "mock_variant_library_sample.csv.gz",
        index=False,
        compression="gzip",
    )
    legacy_full = SYNTHETIC_DIR / "mock_variant_library.csv.gz"
    if legacy_full.exists():
        legacy_full.unlink()
    selected.to_csv(SYNTHETIC_DIR / "mock_selected_hits.csv", index=False)

    growth = simulate_growth_circuit()
    growth.to_csv(SYNTHETIC_DIR / "mock_growth_circuit.csv", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.5))

    ax = axes[0, 0]
    sizes = np.logspace(3, np.log10(5e8), 300)
    for rate, color in (
        (1e-4, "#059669"),
        (1e-6, "#2563EB"),
        (1e-8, "#DC2626"),
    ):
        ax.plot(
            sizes,
            probability_at_least_one(sizes, rate),
            color=color,
            linewidth=2,
            label=f"beneficial frequency = {rate:.0e}",
        )
    ax.axvline(5e8, color="#111827", linestyle="--", linewidth=1)
    ax.set_xscale("log")
    ax.set(
        xlabel="Library size",
        ylabel="P(at least one beneficial variant)",
        title="Why selection at 10^8 scale changes the search problem",
    )
    ax.legend(frameon=False)
    add_panel_label(ax, "A")

    ax = axes[0, 1]
    background = library.sample(12_000, random_state=SEED)
    ax.scatter(
        background["catalytic_gain_log"],
        background["stability_gain_log"],
        c="#CBD5E1",
        s=8,
        alpha=0.25,
        linewidth=0,
        label="mock library",
    )
    ax.scatter(
        selected["catalytic_gain_log"],
        selected["stability_gain_log"],
        c=np.where(
            selected["stability_driven_false_positive"], "#F97316", "#2563EB"
        ),
        s=28,
        alpha=0.85,
        edgecolor="white",
        linewidth=0.3,
        label="selected hits",
    )
    ax.axvline(0.3, color="#F97316", linestyle="--", linewidth=1)
    ax.set(
        xlabel="True catalytic gain (mock log units)",
        ylabel="Stability gain (mock log units)",
        title="SYNTHETIC: growth selection also rewards stability",
    )
    add_panel_label(ax, "B")

    ax = axes[1, 0]
    for condition, group in growth.groupby("condition", sort=False):
        ax.plot(
            group["time_h"] / 24,
            group["relative_biomass"],
            linewidth=2,
            label=condition,
        )
    ax.set(
        xlabel="Time (days)",
        ylabel="Relative biomass",
        title="SYNTHETIC: lysine release couples activity to growth",
    )
    ax.legend(frameon=False)
    add_panel_label(ax, "C")

    ax = axes[1, 1]
    categories = pd.Series(
        {
            "Activity-driven": int(selected["activity_driven_hit"].sum()),
            "Mixed/ambiguous": int(
                len(selected)
                - selected["activity_driven_hit"].sum()
                - selected["stability_driven_false_positive"].sum()
            ),
            "Stability-driven": int(
                selected["stability_driven_false_positive"].sum()
            ),
        }
    )
    ax.bar(
        categories.index,
        categories.values,
        color=["#2563EB", "#94A3B8", "#F97316"],
    )
    ax.set(
        ylabel="Selected variants (mock)",
        title="Why biochemical secondary screening remains essential",
    )
    ax.tick_params(axis="x", rotation=20)
    add_panel_label(ax, "D")

    fig.suptitle(
        "Growth-coupled selection: mechanistic mock analyses",
        fontsize=14,
        fontweight="bold",
    )
    save_figure(fig, "05_synthetic_growth_selection.png")

    p_one_at_5e8 = {
        f"{rate:.0e}": float(probability_at_least_one(np.array([5e8]), rate)[0])
        for rate in (1e-4, 1e-6, 1e-8)
    }
    update_metrics(
        "synthetic_selection",
        {
            "mock_library_n": len(library),
            "mock_selected_n": len(selected),
            "mock_activity_driven_hits_n": int(
                selected["activity_driven_hit"].sum()
            ),
            "mock_stability_driven_false_positives_n": int(
                selected["stability_driven_false_positive"].sum()
            ),
            "probability_at_least_one_hit_in_5e8": p_one_at_5e8,
            "label": (
                "All values in this section are synthetic method demonstrations, "
                "not experimental results from the paper."
            ),
        },
    )


if __name__ == "__main__":
    main()
