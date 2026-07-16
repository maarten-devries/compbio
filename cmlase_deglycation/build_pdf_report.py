from __future__ import annotations

import argparse
import json
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)
from PIL import Image as PILImage


ROOT = Path(__file__).resolve().parent
FIGURES = ROOT / "results" / "figures"
METRICS = ROOT / "results" / "metrics.json"

NAVY = colors.HexColor("#0F172A")
BLUE = colors.HexColor("#2563EB")
SLATE = colors.HexColor("#475569")
LIGHT = colors.HexColor("#F1F5F9")
RED = colors.HexColor("#DC2626")
AMBER = colors.HexColor("#F59E0B")
GREEN = colors.HexColor("#059669")


def pct(value: float, digits: int = 0) -> str:
    return f"{100 * value:.{digits}f}%"


def figure(path: Path, max_width: float = 7.1 * inch, max_height: float = 5.8 * inch) -> Image:
    with PILImage.open(path) as image:
        width, height = image.size
    scale = min(max_width / width, max_height / height)
    return Image(str(path), width=width * scale, height=height * scale)


def page_decor(canvas, doc) -> None:
    canvas.saveState()
    width, height = letter
    canvas.setStrokeColor(colors.HexColor("#CBD5E1"))
    canvas.line(0.65 * inch, 0.52 * inch, width - 0.65 * inch, 0.52 * inch)
    canvas.setFont("Helvetica", 7.5)
    canvas.setFillColor(SLATE)
    canvas.drawString(0.68 * inch, 0.34 * inch, "CMLase computational companion")
    canvas.drawRightString(width - 0.68 * inch, 0.34 * inch, f"Page {doc.page}")
    canvas.restoreState()


def build(output_path: Path) -> None:
    metrics = json.loads(METRICS.read_text())
    scaffold = metrics["scaffold_discovery"]
    evolution = metrics["kinetics_and_evolution"]
    protein = metrics["protein_repair"]
    tissue = metrics["tissue_repair"]

    styles = getSampleStyleSheet()
    styles.add(
        ParagraphStyle(
            name="TitleBig",
            parent=styles["Title"],
            fontName="Helvetica-Bold",
            fontSize=25,
            leading=29,
            textColor=NAVY,
            alignment=TA_LEFT,
            spaceAfter=14,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Subtitle",
            parent=styles["Normal"],
            fontSize=11.5,
            leading=16,
            textColor=SLATE,
            spaceAfter=14,
        )
    )
    styles.add(
        ParagraphStyle(
            name="H1x",
            parent=styles["Heading1"],
            fontName="Helvetica-Bold",
            fontSize=17,
            leading=20,
            textColor=NAVY,
            spaceBefore=6,
            spaceAfter=9,
        )
    )
    styles.add(
        ParagraphStyle(
            name="H2x",
            parent=styles["Heading2"],
            fontName="Helvetica-Bold",
            fontSize=12.5,
            leading=15,
            textColor=BLUE,
            spaceBefore=7,
            spaceAfter=5,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Bodyx",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=9.4,
            leading=13.2,
            textColor=colors.HexColor("#1E293B"),
            spaceAfter=7,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Smallx",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=7.7,
            leading=10.4,
            textColor=SLATE,
            spaceAfter=5,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Callout",
            parent=styles["BodyText"],
            fontName="Helvetica-Bold",
            fontSize=10.5,
            leading=15,
            textColor=NAVY,
            backColor=LIGHT,
            borderColor=colors.HexColor("#CBD5E1"),
            borderWidth=0.6,
            borderPadding=10,
            spaceBefore=6,
            spaceAfter=12,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Captionx",
            parent=styles["BodyText"],
            fontName="Helvetica-Oblique",
            fontSize=7.6,
            leading=10,
            textColor=SLATE,
            alignment=TA_CENTER,
            spaceBefore=4,
            spaceAfter=8,
        )
    )

    doc = SimpleDocTemplate(
        str(output_path),
        pagesize=letter,
        leftMargin=0.68 * inch,
        rightMargin=0.68 * inch,
        topMargin=0.65 * inch,
        bottomMargin=0.7 * inch,
        title="Reconstructing enzymatic reversal of protein chemical aging",
        author="Codex computational companion",
    )

    body = styles["Bodyx"]
    small = styles["Smallx"]
    story = []

    story.append(Spacer(1, 0.4 * inch))
    story.append(
        Paragraph(
            "Reconstructing enzymatic reversal<br/>of protein chemical aging",
            styles["TitleBig"],
        )
    )
    story.append(
        Paragraph(
            "A runnable, data-audited computational companion to Trabosh et al., "
            "Nature Communications 17, 5926 (2026).",
            styles["Subtitle"],
        )
    )
    story.append(
        Paragraph(
            "<b>Bottom line:</b> the released quantitative data support the narrow "
            "claim that stable CML damage can be enzymatically converted back toward "
            "lysine on model proteins and in ex vivo human tissue. The paper is a "
            "molecular repair proof of concept, not yet evidence of tissue or organismal rejuvenation.",
            styles["Callout"],
        )
    )

    key_data = [
        ["Measured result", "Reconstructed value"],
        ["Protein activity, WT CrGO to CMLase", f"{evolution['protein_activity_fold_wt_to_final']:.1f}-fold"],
        ["BSA sites at least 5% repaired", f"{protein['sites_considered_repaired_ge5_percent']} of {protein['sites_total']}"],
        ["BSA sites above 50% repair", str(protein["sites_repair_gt_50_percent"])],
        ["Lens total CML by LC-MS/MS", pct(tissue["lens_lc_ms"]["reduction_fraction"]) + " lower"],
        ["Lens ELISA", pct(tissue["lens_elisa"]["reduction_fraction"]) + " lower"],
        ["75-year artery DAB vs inactive enzyme", pct(tissue["artery_75_year"]["reduction_vs_inactive_fraction"]) + " lower"],
    ]
    table = Table(key_data, colWidths=[4.2 * inch, 2.2 * inch], repeatRows=1)
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), NAVY),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTNAME", (0, 1), (-1, -1), "Helvetica"),
                ("FONTSIZE", (0, 0), (-1, -1), 8.4),
                ("LEADING", (0, 0), (-1, -1), 11),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, LIGHT]),
                ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#CBD5E1")),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 7),
                ("RIGHTPADDING", (0, 0), (-1, -1), 7),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
            ]
        )
    )
    story.append(table)
    story.append(Spacer(1, 0.12 * inch))
    story.append(
        Paragraph(
            "Measured analyses use the authors' Source Data workbook. Mock structural-screen, "
            "growth-selection, and histology demonstrations are explicitly labeled SYNTHETIC "
            "and stored separately.",
            small,
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("1. The story as an engineering sequence", styles["H1x"]))
    story.append(
        Paragraph(
            "CML is chemically stable and historically treated as irreversible once installed "
            "on proteins. The authors began with a chemical analogy: the carboxymethyl-amino "
            "portion of CML resembles a glycine-oxidase substrate. BsGO confirmed the chemistry "
            "on free CML, but neither BsGO nor Bs1GO could accept CML inside a peptide. The "
            "bottleneck was therefore substrate access, not reaction feasibility.",
            body,
        )
    )
    story.append(
        Paragraph(
            f"The Source Data workbook contains {scaffold['released_sequences_n']} enzyme sequences. "
            f"CrGO is {scaffold['crgo_length_aa']} amino acids long, {abs(scaffold['crgo_length_difference_vs_bs1go'])} "
            "residues shorter than Bs1GO. This supports a compact-scaffold story, but the exact "
            "44,783-structure AlphaFold screen cannot be reproduced because the per-candidate "
            "structures, atom counts, and ranking were not released.",
            body,
        )
    )
    story.append(figure(FIGURES / "01_scaffold_discovery.png", max_height=5.3 * inch))
    story.append(
        Paragraph(
            "Figure 1. Released sequence evidence and a separate synthetic candidate-level screen. "
            "The synthetic panel demonstrates the missing computation and is not experimental evidence.",
            styles["Captionx"],
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("2. Kinetics locate the real bottleneck", styles["H1x"]))
    story.append(
        Paragraph(
            "Independent Michaelis-Menten refits recover the published parameter values closely. "
            "BsGO is fastest on free CML, Bs1GO has stronger apparent affinity, and CrGO is the "
            "only released scaffold with detectable saturable activity on AA-CML-AA. The best "
            "free-substrate catalyst was not the best protein-repair starting point.",
            body,
        )
    )
    story.append(figure(FIGURES / "02_kinetics_and_evolution.png", max_height=5.35 * inch))
    story.append(
        Paragraph(
            "Figure 2. Replicate-level kinetic fits, CML-BSA time courses, and independent first-hour slope refits.",
            styles["Captionx"],
        )
    )
    story.append(
        Paragraph(
            "The first-hour refits correlate almost perfectly with the source-data velocity summary "
            f"(r = {evolution['source_vs_refit_velocity_correlation']:.4f}). This provides a direct "
            "check that the plotted activity trajectory follows from the released measurements.",
            body,
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("3. Directed evolution solved different problems in stages", styles["H1x"]))
    story.append(
        Paragraph(
            "The five rounds were not simply repeated random mutation. They alternated between "
            "exploration and mechanism: error-prone PCR, loop shortening, active-site borrowing "
            "from a high-affinity homolog, stability combination, and finally peptide selection "
            "across diverse neighboring residues.",
            body,
        )
    )
    story.append(figure(FIGURES / "02_evolution_cross_substrate_transfer.png", max_height=4.6 * inch))
    story.append(
        Paragraph(
            "Figure 3. Activity normalized to WT CrGO. Protein activity rose about "
            f"{evolution['protein_activity_fold_wt_to_final']:.1f}-fold even though selection "
            "used only free CML or short peptide substrates.",
            styles["Captionx"],
        )
    )
    story.append(
        Paragraph(
            "<b>Audit note:</b> Supplementary Table 2 lists A59G/A196S/Q212K for CrGO-794, "
            "whereas the main text lists A61G/A198S/Q214K. The likely explanation is numbering "
            "before versus after the two-residue loop deletion.",
            styles["Callout"],
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("4. Protein repair is broad but not uniform", styles["H1x"]))
    story.append(
        Paragraph(
            "The multi-protein ELISA panel reconstructs reductions of 53% for BSA, 97% for casein, "
            "80% for collagen, 91% for eye total-protein extract, and 89% for hemoglobin. "
            "Proteomics is more informative than the bulk antibody signal: it shows which lysines "
            "were repaired and which remained resistant.",
            body,
        )
    )
    story.append(figure(FIGURES / "03_protein_and_site_repair.png", max_height=5.35 * inch))
    story.append(
        Paragraph(
            f"Figure 4. {protein['sites_considered_repaired_ge5_percent']} of {protein['sites_total']} "
            f"sites exceed 5% repair, {protein['sites_repair_gt_50_percent']} exceed 50%, "
            f"and {protein['sites_repair_gt_90_percent']} exceed 90%. Nearly resistant sites are "
            + ", ".join(f"K{x}" for x in protein["sites_repair_lt_5_percent"])
            + ".",
            styles["Captionx"],
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("5. Flexibility helps, but sequence environment matters", styles["H1x"]))
    story.append(
        Paragraph(
            f"The released B-factor analysis gives Spearman r = {protein['released_bfactor_spearman_r']:.3f}, "
            f"p = {protein['released_bfactor_spearman_p']:.4f}. Recomputing residue B-factors from "
            f"PDB 4F5S agrees strongly with the released values (r = "
            f"{protein['released_vs_pdb_recomputed_bfactor_correlation']:.3f}). "
            "Flexibility is therefore a reproducible but weak predictor, not a sufficient explanation.",
            body,
        )
    )
    story.append(figure(FIGURES / "03_sequence_context_extension.png", max_height=3.9 * inch))
    story.append(
        Paragraph(
            "Figure 5. Exploratory sequence-context tests using UniProt P02769. Neighboring "
            "cysteines associate with higher repair, while bulky hydrophobic residues after the "
            "modified lysine associate with lower repair. These analyses are hypothesis-generating "
            "because there are only 33 sites and the features are correlated.",
            styles["Captionx"],
        )
    )
    story.append(
        Paragraph(
            "A useful mechanistic model is multiplicative: a site must be exposed, flexible enough "
            "to approach the enzyme, correctly oriented, and compatible with the electrostatic and "
            "steric environment of the active-site channel. Failure at any one step can create a resistant site.",
            body,
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("6. Human tissue establishes ex vivo chemical repair", styles["H1x"]))
    story.append(
        Paragraph(
            f"The lens is the cleanest endogenous-CML test. Hydrolysis plus LC-MS/MS gives a "
            f"{pct(tissue['lens_lc_ms']['reduction_fraction'])} reduction, while ELISA gives "
            f"{pct(tissue['lens_elisa']['reduction_fraction'])}. The larger antibody effect is "
            "consistent with accessibility bias: exposed epitopes are easier for both antibody "
            "and enzyme to reach, while LC-MS/MS measures the total CML pool after hydrolysis.",
            body,
        )
    )
    story.append(figure(FIGURES / "04_human_tissue_repair.png", max_height=5.25 * inch))
    story.append(
        Paragraph(
            "Figure 6. Reconstructed lens, artery, and skin effects. The released artery values "
            f"give {pct(tissue['artery_75_year']['reduction_vs_inactive_fraction'])} lower DAB "
            "signal than inactive enzyme, somewhat below the manuscript text's 'more than 70%' statement.",
            styles["Captionx"],
        )
    )
    story.append(
        Paragraph(
            "<b>Replication warning:</b> the lens triplicates are technical replicates from one "
            "64-year donor. The artery and skin n values are aligned spatial regions from individual "
            "donors, not independent biological replicates. These data demonstrate ex vivo chemistry, "
            "not a population-level treatment effect.",
            styles["Callout"],
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("7. The selection circuit is powerful and confounded", styles["H1x"]))
    story.append(
        Paragraph(
            "A peptidyl-CML substrate enters the periplasm. Active oxidase converts CML to lysine; "
            "periplasmic trypsin then creates smaller fragments that enter the cytoplasm and rescue "
            "a lysine auxotroph. This converts rare catalysis into colony growth and enables libraries "
            "above 100 million variants.",
            body,
        )
    )
    story.append(figure(FIGURES / "05_synthetic_growth_selection.png", max_height=5.3 * inch))
    story.append(
        Paragraph(
            "Figure 7. Synthetic method demonstrations. Growth selection can reward catalytic "
            "activity, folding, expression, secretion, or stability. The authors observed this "
            "directly, which is why biochemical secondary screening was essential.",
            styles["Captionx"],
        )
    )
    story.append(PageBreak())

    story.append(Paragraph("8. What remains unproven", styles["H1x"]))
    limitations = [
        "Restored collagen elasticity, arterial compliance, lens transparency, or skin mechanics.",
        "Reduced RAGE binding, NF-kB signaling, inflammation, or fibrosis after repair.",
        "Penetration into intact living extracellular matrix at a useful dose.",
        "Pharmacokinetics, immunogenicity, repeat dosing, and in vivo safety.",
        "Complete off-target characterization, including protein N-terminal carboxymethylation.",
        "Safe local handling of hydrogen peroxide and glyoxylate during concentrated repair.",
        "Efficacy in an animal intervention or a human study.",
    ]
    for item in limitations:
        story.append(Paragraph(f"- {item}", body))
    story.append(
        Paragraph(
            "The translational problem is no longer whether the bond can be broken. It is whether "
            "enough enzyme can reach the right sites in living tissue, repair the modifications that "
            "actually drive dysfunction, and do so without creating immunological or oxidative liabilities.",
            styles["Callout"],
        )
    )

    story.append(Paragraph("9. Data release and next analysis", styles["H1x"]))
    story.append(
        Paragraph(
            "Available: Source Data workbook, Supplementary PDF, UniProt P02769, and PDB 4F5S. "
            "Unavailable as analysis-ready raw data: the 44,783-candidate structural table, colony-level "
            "library data, whole-slide histology files and ROI masks, and raw spectra at the time of assembly.",
            body,
        )
    )
    story.append(
        Paragraph(
            "The article reports PRIDE accession PXD070124. On 2026-07-16, the PRIDE v2 and v3 project "
            "endpoints returned that the accession was not in the database. Once accessible, the best "
            "extension is an independent Glu-C proteomics search with variable CML (+58.005 Da), "
            "site-localization control, and peptide-level uncertainty.",
            body,
        )
    )
    story.append(
        Paragraph(
            "Primary links:<br/>"
            '<link href="https://www.nature.com/articles/s41467-026-75141-2">Article</link> | '
            '<link href="https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-75141-2/MediaObjects/41467_2026_75141_MOESM4_ESM.xlsx">Source Data</link> | '
            '<link href="https://www.rcsb.org/structure/4F5S">PDB 4F5S</link> | '
            '<link href="https://rest.uniprot.org/uniprotkb/P02769.fasta">UniProt P02769</link>',
            small,
        )
    )

    doc.build(story, onFirstPage=page_decor, onLaterPages=page_decor)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "CMLase_computational_companion.pdf",
    )
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    build(args.output)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
