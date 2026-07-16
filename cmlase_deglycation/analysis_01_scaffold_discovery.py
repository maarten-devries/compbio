# %% Imports and setup
from __future__ import annotations

from difflib import SequenceMatcher

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

from common import (
    SYNTHETIC_DIR,
    TABLE_DIR,
    add_panel_label,
    ensure_dirs,
    load_sheet,
    save_figure,
    set_plot_style,
    update_metrics,
)


SEED = 20260716
HIGHLIGHTS = {"BsGO", "Bs1GO", "CrGO", "CEGO", "CtGO"}


# %% Sequence-level context for the structural screen
def sequence_similarity(reference: str, query: str) -> dict[str, float | int]:
    """Fast similarity summary; it does not claim helix-specific alignment."""
    matcher = SequenceMatcher(None, reference, query, autojunk=False)
    matched = 0
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            matched += i2 - i1
    return {
        "sequence_match_ratio": matcher.ratio(),
        "matched_residues": matched,
    }


def kmers(sequence: str, k: int = 3) -> set[str]:
    return {sequence[i : i + k] for i in range(len(sequence) - k + 1)}


def jaccard(a: set[str], b: set[str]) -> float:
    union = a | b
    return len(a & b) / len(union) if union else 0.0


def parse_released_sequences() -> pd.DataFrame:
    raw = load_sheet("Figure 1B")
    frame = pd.DataFrame(
        {
            "enzyme": raw.iloc[:, 0].astype(str).str.lstrip(">"),
            "sequence": raw.iloc[:, 1].astype(str).str.replace(" ", "", regex=False),
        }
    )
    frame["length_aa"] = frame["sequence"].str.len()
    reference = frame.loc[frame["enzyme"] == "Bs1GO", "sequence"].iloc[0]
    surrogate = frame["sequence"].map(lambda seq: sequence_similarity(reference, seq))
    surrogate_df = pd.DataFrame(surrogate.tolist())
    frame = pd.concat([frame, surrogate_df], axis=1)
    frame["length_difference_vs_bs1go"] = frame["length_aa"] - len(reference)
    frame["highlight"] = frame["enzyme"].isin(HIGHLIGHTS)
    return frame


def make_synthetic_structural_screen(n: int = 44_783) -> pd.DataFrame:
    """
    Mock the unreleased candidate-level AlphaFold screen.

    The distribution is calibrated only to reproduce the scale stated in the
    methods: about 44,783 length-filtered structures and fewer than 50 large
    helix-a9 deletions.
    """
    rng = np.random.default_rng(SEED)
    lengths = np.clip(rng.normal(380, 70, size=n), 250, 650).round().astype(int)
    rare = rng.random(n) < 0.0008
    deletion = np.where(
        rare,
        rng.integers(10, 26, size=n),
        np.clip(
            np.maximum(0, rng.normal(2.0, 2.2, size=n)).round().astype(int),
            0,
            9,
        ),
    )
    compactness = np.clip(1.0 - np.abs(lengths - 340) / 420, 0, 1)
    accessibility = 0.09 * deletion + 0.5 * compactness + rng.normal(0, 0.25, n)
    peptide_activity = np.exp(-6.3 + 1.25 * accessibility + rng.normal(0, 0.7, n))
    frame = pd.DataFrame(
        {
            "candidate_id": [f"mock_{i:05d}" for i in range(n)],
            "length_aa": lengths,
            "helix_a9_deletion_aa": deletion,
            "accessibility_score": accessibility,
            "mock_peptide_activity": peptide_activity,
            "synthetic": True,
        }
    )
    return frame


def main() -> None:
    ensure_dirs()
    set_plot_style()

    sequences = parse_released_sequences()
    sequences.to_csv(TABLE_DIR / "released_sequence_screen.csv", index=False)

    # K-mer distances provide a fast, transparent sequence family overview.
    signatures = [kmers(seq) for seq in sequences["sequence"]]
    n = len(signatures)
    similarity = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            similarity[i, j] = similarity[j, i] = jaccard(
                signatures[i], signatures[j]
            )
    distances = np.clip(1.0 - similarity, 0, 1)
    condensed = squareform(distances, checks=False)
    hierarchy = linkage(condensed, method="average")

    synthetic = make_synthetic_structural_screen()
    synthetic.to_csv(
        SYNTHETIC_DIR / "mock_44783_structure_screen.csv.gz",
        index=False,
        compression="gzip",
    )

    colors = [
        "#F97316" if name == "BsGO" else
        "#DC2626" if name == "Bs1GO" else
        "#2563EB" if name == "CrGO" else
        "#7C3AED" if name == "CEGO" else
        "#059669" if name == "CtGO" else
        "#94A3B8"
        for name in sequences["enzyme"]
    ]

    fig = plt.figure(figsize=(13, 10))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], hspace=0.35, wspace=0.28)

    ax = fig.add_subplot(grid[0, 0])
    ax.scatter(
        sequences["length_aa"],
        sequences["sequence_match_ratio"],
        c=colors,
        s=np.where(sequences["highlight"], 75, 28),
        alpha=0.9,
        edgecolor="white",
        linewidth=0.5,
    )
    for row in sequences.loc[sequences["highlight"]].itertuples():
        ax.annotate(
            row.enzyme,
            (row.length_aa, row.sequence_match_ratio),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=8,
        )
    ax.set(
        xlabel="Sequence length (aa)",
        ylabel="Fast sequence similarity to Bs1GO",
        title="Released sequences: CrGO is compact and sequence-divergent",
    )
    add_panel_label(ax, "A")

    ax = fig.add_subplot(grid[0, 1])
    rank = sequences.sort_values("length_aa", ascending=False).tail(18)
    bar_colors = [
        "#2563EB" if name == "CrGO" else "#DC2626" if name == "Bs1GO" else "#94A3B8"
        for name in rank["enzyme"]
    ]
    ax.barh(rank["enzyme"], rank["length_aa"], color=bar_colors)
    ax.axvline(
        sequences.loc[sequences["enzyme"] == "Bs1GO", "length_aa"].iloc[0],
        color="#DC2626",
        linestyle="--",
        linewidth=1,
        label="Bs1GO length",
    )
    ax.set(
        xlabel="Sequence length (aa)",
        title="Shortest released enzyme sequences",
    )
    ax.legend(frameon=False)
    add_panel_label(ax, "B")

    ax = fig.add_subplot(grid[1, 0])
    dendrogram(
        hierarchy,
        labels=sequences["enzyme"].tolist(),
        orientation="right",
        leaf_font_size=6,
        color_threshold=0.52 * hierarchy[:, 2].max(),
        above_threshold_color="#94A3B8",
        ax=ax,
    )
    ax.set(
        xlabel="Average-linkage distance (3-mer Jaccard)",
        title="Sequence-family reconstruction from released FASTA entries",
    )
    ax.grid(False)
    add_panel_label(ax, "C")

    ax = fig.add_subplot(grid[1, 1])
    sample = synthetic.sample(6_000, random_state=SEED)
    ax.scatter(
        sample["helix_a9_deletion_aa"],
        sample["mock_peptide_activity"],
        c=sample["accessibility_score"],
        cmap="viridis",
        s=9,
        alpha=0.35,
        linewidth=0,
    )
    hits = synthetic.loc[synthetic["helix_a9_deletion_aa"] >= 10]
    ax.scatter(
        hits["helix_a9_deletion_aa"],
        hits["mock_peptide_activity"],
        color="#DC2626",
        s=18,
        alpha=0.8,
        label=f"synthetic deletion hits (n={len(hits)})",
    )
    ax.set_yscale("log")
    ax.set(
        xlabel="Mock helix-a9 deletion (aa)",
        ylabel="Mock peptide activity (a.u.)",
        title="SYNTHETIC: candidate-level structural screen",
    )
    ax.legend(frameon=False)
    add_panel_label(ax, "D")

    fig.suptitle(
        "Scaffold discovery: released sequence evidence and a transparent screen surrogate",
        fontsize=14,
        fontweight="bold",
        y=0.995,
    )
    save_figure(fig, "01_scaffold_discovery.png")

    crgo = sequences.loc[sequences["enzyme"] == "CrGO"].iloc[0]
    bs1go = sequences.loc[sequences["enzyme"] == "Bs1GO"].iloc[0]
    update_metrics(
        "scaffold_discovery",
        {
            "released_sequences_n": len(sequences),
            "crgo_length_aa": crgo["length_aa"],
            "bs1go_length_aa": bs1go["length_aa"],
            "crgo_length_difference_vs_bs1go": crgo["length_aa"] - bs1go["length_aa"],
            "synthetic_screen_candidates_n": len(synthetic),
            "synthetic_candidates_with_deletion_ge_10_n": len(hits),
            "interpretation": (
                "The released sequences support a compact CrGO scaffold, but the "
                "paper's actual structural atom-count screen cannot be exactly "
                "reproduced because candidate-level structures and scores were not released."
            ),
        },
    )


if __name__ == "__main__":
    main()
