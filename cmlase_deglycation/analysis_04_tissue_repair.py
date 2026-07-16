# %% Imports and setup
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.stats import ttest_rel

from common import (
    SYNTHETIC_DIR,
    TABLE_DIR,
    add_panel_label,
    bootstrap_ratio_reduction,
    ensure_dirs,
    load_sheet,
    save_figure,
    set_plot_style,
    update_metrics,
)


SEED = 20260716


def two_group_sheet(sheet: str, label: str) -> tuple[pd.DataFrame, dict[str, float]]:
    raw = load_sheet(sheet)
    control_name = str(raw.iloc[0, 0])
    treated_name = str(raw.iloc[0, 1])
    control = pd.to_numeric(raw.iloc[1:, 0], errors="coerce").dropna().to_numpy(float)
    treated = pd.to_numeric(raw.iloc[1:, 1], errors="coerce").dropna().to_numpy(float)
    records = []
    for condition, values in ((control_name, control), (treated_name, treated)):
        for replicate, value in enumerate(values, start=1):
            records.append(
                {
                    "assay": label,
                    "condition": condition,
                    "replicate": replicate,
                    "value": value,
                }
            )
    estimate, lo, hi = bootstrap_ratio_reduction(control, treated)
    p_value = float(ttest_rel(control, treated).pvalue)
    summary = {
        "control_mean": float(control.mean()),
        "treated_mean": float(treated.mean()),
        "reduction_fraction": estimate,
        "bootstrap_ci_low": lo,
        "bootstrap_ci_high": hi,
        "paired_technical_replicate_p": p_value,
        "n_technical_replicates": len(control),
    }
    return pd.DataFrame(records), summary


def parse_artery() -> tuple[pd.DataFrame, dict[str, float]]:
    raw = load_sheet("Figure 4E")
    raw.columns = raw.iloc[0]
    data = raw.iloc[1:].reset_index(drop=True).apply(pd.to_numeric, errors="coerce")
    long = data.melt(var_name="condition", value_name="relative_dab_od")
    long["region"] = long.groupby("condition").cumcount() + 1
    estimate, lo, hi = bootstrap_ratio_reduction(data["CeGO763"], data["CMLase"])
    return long, {
        "inactive_control_mean": float(data["CeGO763"].mean()),
        "cmlase_mean": float(data["CMLase"].mean()),
        "reduction_vs_inactive_fraction": estimate,
        "bootstrap_ci_low": lo,
        "bootstrap_ci_high": hi,
        "n_spatial_regions": len(data),
    }


def parse_skin() -> tuple[pd.DataFrame, dict[str, dict[str, float]]]:
    raw = load_sheet("Supplementary Figure 4-6")
    blocks = {
        "74-year epidermis": (1, 2, 6),
        "74-year dermis": (8, 9, 13),
        "31-year epidermis": (15, 16, 20),
        "31-year dermis": (22, 23, 27),
    }
    records = []
    summary: dict[str, dict[str, float]] = {}
    for tissue, (header_row, start, stop) in blocks.items():
        columns = [str(x) for x in raw.iloc[header_row, :4]]
        block = raw.iloc[start:stop, :4].copy()
        block.columns = columns
        block = block.apply(pd.to_numeric, errors="coerce")
        for condition in columns:
            for region, value in enumerate(block[condition], start=1):
                records.append(
                    {
                        "tissue": tissue,
                        "condition": condition,
                        "region": region,
                        "relative_dab_od": value,
                    }
                )
        estimate, lo, hi = bootstrap_ratio_reduction(
            block["CeGO763"], block["CMLase"]
        )
        summary[tissue] = {
            "inactive_control_mean": float(block["CeGO763"].mean()),
            "cmlase_mean": float(block["CMLase"].mean()),
            "reduction_vs_inactive_fraction": estimate,
            "bootstrap_ci_low": lo,
            "bootstrap_ci_high": hi,
            "n_spatial_regions": len(block),
        }
    return pd.DataFrame(records), summary


def synthetic_hd_ab_image(
    *, seed: int, dab_strength: float, shape: tuple[int, int] = (240, 340)
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Generate a mock H-DAB histology image and recover the DAB channel.

    This is a method demonstration only. It is not trained on, or extracted
    from, the paper's tissue images.
    """
    rng = np.random.default_rng(seed)
    height, width = shape
    yy, xx = np.mgrid[:height, :width]
    ellipse = ((xx - 0.50 * width) / (0.47 * width)) ** 2 + (
        (yy - 0.52 * height) / (0.39 * height)
    ) ** 2
    waviness = 0.05 * np.sin(xx / 17) + 0.04 * np.cos(yy / 23)
    tissue_mask = ellipse < (1.0 + waviness)

    nuclei_seed = np.zeros(shape, dtype=float)
    ys = rng.integers(25, height - 25, size=180)
    xs = rng.integers(25, width - 25, size=180)
    nuclei_seed[ys, xs] = rng.uniform(0.6, 1.2, size=len(xs))
    hematoxylin = gaussian_filter(nuclei_seed, sigma=(2.1, 4.0))
    hematoxylin /= max(hematoxylin.max(), 1e-9)
    hematoxylin *= tissue_mask

    dab_texture = gaussian_filter(rng.random(shape), sigma=9)
    dab_texture = (dab_texture - dab_texture.min()) / (
        dab_texture.max() - dab_texture.min()
    )
    dab_concentration = dab_strength * (0.20 + 0.80 * dab_texture) * tissue_mask

    # Optical-density vectors conventionally used for hematoxylin and DAB.
    stain_matrix = np.array(
        [
            [0.65, 0.27],
            [0.70, 0.57],
            [0.29, 0.78],
        ],
        dtype=float,
    )
    stain_matrix /= np.linalg.norm(stain_matrix, axis=0, keepdims=True)
    concentrations = np.stack([0.75 * hematoxylin, dab_concentration], axis=-1)
    optical_density = concentrations @ stain_matrix.T
    optical_density += 0.01 * tissue_mask[..., None]
    rgb = np.clip(255 * np.power(10.0, -optical_density), 0, 255).astype(np.uint8)
    rgb[~tissue_mask] = 250

    observed_od = -np.log10((rgb.astype(float) + 1.0) / 256.0)
    recovered = observed_od.reshape(-1, 3) @ np.linalg.pinv(stain_matrix.T)
    recovered_dab = recovered[:, 1].reshape(shape)
    recovered_dab = np.clip(recovered_dab, 0, None)

    dab_gray = 255 * np.power(10.0, -recovered_dab)
    mean_roi = float(dab_gray[tissue_mask].mean())
    mean_background = float(dab_gray[~tissue_mask].mean())
    relative_od = float(-np.log10(mean_roi / mean_background))
    return rgb, recovered_dab, tissue_mask, relative_od


def plot_group(ax: plt.Axes, frame: pd.DataFrame, title: str, ylabel: str) -> None:
    order = frame["condition"].drop_duplicates().tolist()
    values = [frame.loc[frame["condition"] == condition, "value"] for condition in order]
    means = [x.mean() for x in values]
    sds = [x.std(ddof=1) for x in values]
    colors = ["white", "#111827"]
    ax.bar(
        np.arange(len(order)),
        means,
        yerr=sds,
        capsize=3,
        color=colors,
        edgecolor="#111827",
    )
    rng = np.random.default_rng(SEED)
    for index, series in enumerate(values):
        jitter = rng.normal(index, 0.035, len(series))
        ax.scatter(jitter, series, color="#64748B", s=25, zorder=3)
    display_order = ["Protein only", "5 uM CMLase"] if len(order) == 2 else order
    ax.set_xticks(
        np.arange(len(order)),
        display_order,
        rotation=12,
        ha="right",
    )
    ax.set(ylabel=ylabel, title=title)


def main() -> None:
    ensure_dirs()
    set_plot_style()

    lens_ms_raw, lens_ms = two_group_sheet("Figure 4A", "Lens LC-MS/MS")
    lens_elisa_raw, lens_elisa = two_group_sheet("Figure 4B", "Lens ELISA")
    lens_raw = pd.concat([lens_ms_raw, lens_elisa_raw], ignore_index=True)
    lens_raw.to_csv(TABLE_DIR / "lens_repair_replicates.csv", index=False)

    artery_raw, artery = parse_artery()
    artery_raw.to_csv(TABLE_DIR / "artery_dab_regions.csv", index=False)
    skin_raw, skin = parse_skin()
    skin_raw.to_csv(TABLE_DIR / "skin_dab_regions.csv", index=False)

    # Measured tissue figure.
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.6))
    fig.subplots_adjust(hspace=0.48, wspace=0.20)
    plot_group(
        axes[0, 0],
        lens_ms_raw,
        f"Lens LC-MS/MS: {100*lens_ms['reduction_fraction']:.0f}% reduction",
        "nmol CML / mg lens protein",
    )
    add_panel_label(axes[0, 0], "A")
    plot_group(
        axes[0, 1],
        lens_elisa_raw,
        f"Lens ELISA: {100*lens_elisa['reduction_fraction']:.0f}% reduction",
        "CML ELISA OD",
    )
    add_panel_label(axes[0, 1], "B")

    ax = axes[1, 0]
    artery_order = ["no Antibody", "Antibody only", "CeGO763", "CMLase"]
    artery_plot = [
        artery_raw.loc[artery_raw["condition"] == condition, "relative_dab_od"]
        for condition in artery_order
    ]
    means = [x.mean() for x in artery_plot]
    sds = [x.std(ddof=1) for x in artery_plot]
    ax.bar(
        np.arange(4),
        means,
        yerr=sds,
        capsize=3,
        color=["#E5E7EB", "white", "#D1D5DB", "#111827"],
        edgecolor="#111827",
    )
    for index, values in enumerate(artery_plot):
        ax.scatter(
            np.full(len(values), index),
            values,
            color="#64748B",
            s=23,
            zorder=3,
        )
    ax.set_xticks(np.arange(4), artery_order, rotation=25, ha="right")
    ax.set(
        ylabel="Relative DAB intensity (OD)",
        title=f"75-year artery: {100*artery['reduction_vs_inactive_fraction']:.0f}% vs inactive enzyme",
    )
    add_panel_label(ax, "C")

    ax = axes[1, 1]
    aged = skin_raw.loc[skin_raw["tissue"].str.startswith("74-year")]
    tissue_order = ["74-year epidermis", "74-year dermis"]
    x = np.arange(len(tissue_order))
    width = 0.35
    for offset, condition, color in (
        (-width / 2, "CeGO763", "#D1D5DB"),
        (width / 2, "CMLase", "#111827"),
    ):
        means = [
            aged.loc[
                (aged["tissue"] == tissue) & (aged["condition"] == condition),
                "relative_dab_od",
            ].mean()
            for tissue in tissue_order
        ]
        sds = [
            aged.loc[
                (aged["tissue"] == tissue) & (aged["condition"] == condition),
                "relative_dab_od",
            ].std(ddof=1)
            for tissue in tissue_order
        ]
        ax.bar(
            x + offset,
            means,
            width,
            yerr=sds,
            capsize=3,
            color=color,
            edgecolor="#111827",
            label=condition,
        )
    ax.set_xticks(x, ["Epidermis", "Dermis"])
    ax.set(
        ylabel="Relative DAB intensity (OD)",
        title="74-year skin: spatial-region quantification",
    )
    ax.legend(frameon=False)
    add_panel_label(ax, "D")

    fig.suptitle(
        "Ex vivo repair of endogenously accumulated CML",
        fontsize=14,
        fontweight="bold",
    )
    save_figure(fig, "04_human_tissue_repair.png")

    # Synthetic H-DAB method demonstration.
    control_rgb, control_dab, mask, control_od = synthetic_hd_ab_image(
        seed=SEED, dab_strength=0.34
    )
    treated_rgb, treated_dab, _, treated_od = synthetic_hd_ab_image(
        seed=SEED, dab_strength=0.10
    )
    plt.imsave(SYNTHETIC_DIR / "mock_histology_inactive.png", control_rgb)
    plt.imsave(SYNTHETIC_DIR / "mock_histology_cmlase.png", treated_rgb)
    synthetic_summary = pd.DataFrame(
        [
            ["Mock inactive enzyme", control_od],
            ["Mock CMLase", treated_od],
        ],
        columns=["condition", "recovered_relative_dab_od"],
    )
    synthetic_summary["synthetic"] = True
    synthetic_summary.to_csv(
        SYNTHETIC_DIR / "mock_histology_deconvolution_summary.csv", index=False
    )

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 6.8))
    axes[0, 0].imshow(control_rgb)
    axes[0, 0].set_title("SYNTHETIC inactive-enzyme tissue")
    axes[0, 1].imshow(treated_rgb)
    axes[0, 1].set_title("SYNTHETIC CMLase-treated tissue")
    im0 = axes[1, 0].imshow(control_dab, cmap="copper", vmin=0, vmax=control_dab.max())
    axes[1, 0].set_title(f"Recovered DAB channel, OD={control_od:.3f}")
    axes[1, 1].imshow(treated_dab, cmap="copper", vmin=0, vmax=control_dab.max())
    axes[1, 1].set_title(f"Recovered DAB channel, OD={treated_od:.3f}")
    for ax in axes.flat:
        ax.axis("off")
    fig.colorbar(im0, ax=axes[1, :].tolist(), shrink=0.75, label="Recovered DAB concentration")
    fig.suptitle(
        "Color-deconvolution demonstration (mock images, not paper data)",
        fontsize=13,
        fontweight="bold",
    )
    save_figure(fig, "04_synthetic_histology_deconvolution.png")

    update_metrics(
        "tissue_repair",
        {
            "lens_lc_ms": lens_ms,
            "lens_elisa": lens_elisa,
            "artery_75_year": artery,
            "skin": skin,
            "synthetic_histology": {
                "inactive_relative_dab_od": control_od,
                "cmlase_relative_dab_od": treated_od,
                "reduction_fraction": 1.0 - treated_od / control_od,
            },
            "inferential_warning": (
                "Lens values are technical replicates from one 64-year donor; artery "
                "and skin n values are spatial regions from individual donors. They "
                "are not independent biological replicates."
            ),
        },
    )


if __name__ == "__main__":
    main()
