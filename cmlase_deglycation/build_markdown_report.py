from __future__ import annotations

import json
from pathlib import Path

from common import METRICS_PATH, PAPER_URL, PRIDE_ACCESSION, ROOT


def pct(value: float | None, digits: int = 0) -> str:
    if value is None:
        return "NA"
    return f"{100 * value:.{digits}f}%"


def main() -> None:
    metrics = json.loads(METRICS_PATH.read_text())
    scaffold = metrics["scaffold_discovery"]
    evolution = metrics["kinetics_and_evolution"]
    protein = metrics["protein_repair"]
    tissue = metrics["tissue_repair"]

    elisa = protein["protein_elisa_repair_fraction"]
    skin = tissue["skin"]

    text = f"""# Reconstructing the CMLase paper as a computational story

## Executive interpretation

The paper is best understood as a sequence of increasingly difficult substrate-access tests.

The chemistry was plausible at the start: glycine oxidases already oxidize a substructure that resembles the carboxymethyl-amino portion of CML. The first failure was not free-CML chemistry but access to a lysine side chain embedded inside a peptide. The authors therefore searched for a glycine-oxidase scaffold with less structure obstructing the active-site entrance, found the unusually compact *Calidithermus roseus* enzyme CrGO, and then used growth-coupled directed evolution to improve activity in stages.

That engineering strategy produced the most interesting conceptual result of the paper: selections performed on free CML and short peptidyl-CML created activity on a full protein. The biochemical and proteomic data then show that the activity is not restricted to one engineered model site. It operates on diverse proteins and on 30 of 33 detected CML-modified BSA sites, although repair efficiency varies greatly from site to site.

The human-tissue experiments establish ex vivo chemical repair, not rejuvenation. CMLase lowers total CML in a lens homogenate and lowers antibody staining in fixed arterial and skin sections. Those are valuable proof-of-concept results. They do not yet establish restored tissue mechanics, reduced RAGE signaling, penetration into intact living extracellular matrix, dosing feasibility, or safety.

## The evidence chain

| Link in the story | Experimental evidence | Computational treatment here | Status |
|---|---|---|---|
| CML chemistry resembles an oxidase substrate | Free-CML activity of glycine oxidases | Michaelis-Menten refits | Measured |
| Peptide access is the bottleneck | BsGO/Bs1GO inactive on AA-CML-AA; CrGO active | Released-sequence deletion surrogate | Partial |
| Rare activity can be selected genetically | Lysine-auxotroph growth circuit and colony plates | Mechanistic growth simulation | Synthetic demonstration |
| Directed evolution improves activity | Five engineered variants and raw H2O2 time courses | First-hour slope refits and cross-substrate fold changes | Measured |
| Protein repair is real and not one scaffold-specific artifact | ELISA, intact-protein controls, and BSA proteomics | Multi-protein effects and 33-site analysis | Measured |
| Endogenous age-related CML is removable ex vivo | Lens LC-MS/MS and tissue IHC | Lens, artery, and skin effect reconstruction | Measured |
| The approach will restore aged tissue function in vivo | Not tested | No computational claim made | Unsupported so far |

## 1. Scaffold discovery: what can and cannot be reproduced

The Source Data workbook contains {scaffold['released_sequences_n']} enzyme sequences used in Figure 1B. This companion parses them directly and creates a fast sequence-family reconstruction. CrGO is {scaffold['crgo_length_aa']} amino acids long, compared with {scaffold['bs1go_length_aa']} amino acids for Bs1GO. That 68-residue length difference is consistent with a substantially more compact scaffold, but sequence length alone cannot localize the specific alpha-9 deletion claimed from the AlphaFold structural comparison.

![Scaffold discovery](results/figures/01_scaffold_discovery.png)

This is only a surrogate for the authors' actual computation. Their methods describe a UniProt/AlphaFold search, length filtering to 44,783 structures, pairwise structural alignment, and an atom-count screen around the alpha-9 region. The candidate-level structure identifiers, atom counts, and ranking were not released. Therefore:

- The 68 displayed sequences and their sequence relationships are reproducible.
- The exact 44,783-structure screen is not reproducible from the release.
- The red synthetic panel demonstrates what such a screen could look like and is stored separately under `results/synthetic/`.

There is also a small reporting inconsistency in the methods: one sentence says 44,783 length-filtered structures and the next says 44,873 were screened. The surrounding text and Results section support 44,783.

## 2. Kinetics: free-CML chemistry versus peptide access

The refitted curves recover the qualitative result cleanly:

- BsGO is the fastest of the three enzymes on free CML.
- Bs1GO has stronger apparent affinity for free CML than BsGO.
- BsGO and Bs1GO have no detectable activity on AA-CML-AA in the released measurements.
- CrGO is slower on free CML but uniquely shows saturable peptide activity.

![Kinetic and evolutionary reconstruction](results/figures/02_kinetics_and_evolution.png)

The important insight is that the best free-CML enzyme is not necessarily the best engineering scaffold for a protein modification. The scaffold has to accept a substrate that includes the entire lysine side chain plus flanking peptide backbone. CrGO trades raw free-substrate performance for access.

The workbook contains replicate-level velocities, whereas Supplementary Table 1 contains the authors' final parameter estimates. The script saves both the refitted apparent parameters and the published values in `results/tables/michaelis_menten_refits.csv`. Small numerical differences are expected because the paper's complete fitting and calibration workflow is not fully encoded in the workbook.

## 3. Directed evolution: a staged solution to a staged problem

The engineering campaign is interpretable as five different optimization moves:

1. Error-prone PCR found CrGO-764 and established that the starting scaffold could be improved.
2. Loop shortening created CrGO-785 and made the active-site entrance more permissive.
3. An active-site library borrowed favorable interactions from CeGO, producing CrGO-794.
4. Stability-associated hits were combined into CrGO-865.
5. Peptide selection across varied neighboring residues produced CrGO-897, the final CMLase.

The released generation summary implies:

- Protein activity increased about {evolution['protein_activity_fold_wt_to_final']:.1f}-fold from WT CrGO to CrGO-897.
- Final small-peptide catalytic efficiency was {evolution['small_peptide_efficiency_fold_wt_to_final']:.1f}-fold above WT, with a peak generation reaching {evolution['small_peptide_efficiency_peak_fold_vs_wt']:.1f}-fold.
- CML-BSA initial velocity increased {evolution['cml_bsa_velocity_fold_crgo764_to_crgo897']:.1f}-fold from the first selected hit CrGO-764 to CrGO-897.

![Cross-substrate transfer](results/figures/02_evolution_cross_substrate_transfer.png)

The strongest engineering lesson is transfer: selection never used a full protein, yet each round improved CML-BSA activity. This suggests that the main latent variables were active-site access, productive positioning of the carboxymethyl-amino group, and stability, rather than recognition of a single peptide sequence.

The mutation numbering deserves care. Supplementary Table 2 lists A59G/A196S/Q212K for CrGO-794, whereas the main text lists A61G/A198S/Q214K. The two-residue loop deletion provides a plausible explanation: one description numbers the post-deletion sequence and the other uses the original scaffold coordinates.

## 4. Protein repair: breadth, heterogeneity, and site context

The multi-protein ELISA panel gives the following reconstructed reductions in antibody-detectable CML:

| Protein | Reconstructed reduction |
|---|---:|
| BSA | {pct(elisa['BSA'])} |
| Casein | {pct(elisa['Casein'])} |
| Collagen | {pct(elisa['Collagen'])} |
| Eye total-protein extract | {pct(elisa['Eye TPE'])} |
| Hemoglobin | {pct(elisa['Hemoglobin'])} |

![Protein and site repair](results/figures/03_protein_and_site_repair.png)

At the site-resolved level:

- {protein['sites_considered_repaired_ge5_percent']} of {protein['sites_total']} detected BSA sites meet the paper's practical repair threshold of at least 5%; {protein['sites_with_lower_mean_cml_after_cmlase']} have a numerically lower mean.
- {protein['sites_repair_gt_50_percent']} sites show more than 50% repair.
- {protein['sites_repair_gt_90_percent']} sites show more than 90% repair.
- Nearly resistant sites (<5% repair) are {', '.join('K'+str(x) for x in protein['sites_repair_lt_5_percent'])}.

The released B-factor analysis gives Spearman r = {protein['released_bfactor_spearman_r']:.3f}, p = {protein['released_bfactor_spearman_p']:.4f}. The companion independently reproduces the rank correlation and also recomputes residue B-factors from PDB 4F5S. The released and recomputed structural values are strongly consistent (r = {protein['released_vs_pdb_recomputed_bfactor_correlation']:.3f}).

![Sequence-context extension](results/figures/03_sequence_context_extension.png)

The sequence-context extension uses the exact BSA sequence from UniProt P02769 and the paper's mature-to-precursor offset of 24 residues. It tests neighboring cysteines, mean local hydropathy, and bulky hydrophobic residues after the modified lysine. These tests are exploratory, not a preregistered confirmation. With only 33 sites and correlated structural features, they should be treated as hypothesis-generating.

The biological interpretation is not “surface exposed equals repaired.” Some exposed lysines are resistant. Productive catalysis likely requires a combination of accessibility, local flexibility, side-chain orientation, electrostatics, and the ability of the flanking protein surface to approach the active-site channel.

## 5. Human tissue: what the data establish

The lens is the cleanest endogenous-CML experiment because one assay directly measures CML after hydrolysis by LC-MS/MS:

- Lens LC-MS/MS reduction: {pct(tissue['lens_lc_ms']['reduction_fraction'])}.
- Lens ELISA reduction: {pct(tissue['lens_elisa']['reduction_fraction'])}.

The larger ELISA effect is consistent with accessibility bias: surface-exposed CML epitopes are both more visible to antibody and more accessible to CMLase, whereas hydrolysis plus LC-MS/MS measures the total CML pool, including buried sites.

The artery and skin analyses reconstruct:

- 75-year artery: {pct(tissue['artery_75_year']['reduction_vs_inactive_fraction'])} lower DAB signal than inactive enzyme.
- 74-year epidermis: {pct(skin['74-year epidermis']['reduction_vs_inactive_fraction'])} lower than inactive enzyme.
- 74-year dermis: {pct(skin['74-year dermis']['reduction_vs_inactive_fraction'])} lower than inactive enzyme.

![Human tissue repair](results/figures/04_human_tissue_repair.png)

These are visually and quantitatively large effects, but the unit of replication is crucial. The lens triplicates are technical replicates from one 64-year donor. The artery n=4 values are four aligned image regions from one 75-year donor. The skin n=4 values are spatial regions from individual 74- and 31-year donors. Statistical tests on these values describe technical consistency, not between-person generalizability.

The raw whole-slide images were not released as separate image files. The companion therefore includes a synthetic H-DAB color-deconvolution demonstration to make the ImageJ/QuPath logic concrete without presenting mock pixels as evidence.

![Synthetic histology method demonstration](results/figures/04_synthetic_histology_deconvolution.png)

## 6. Why the selection architecture is clever

The genetic circuit converts an otherwise difficult enzymatic screen into survival:

1. A CML-containing seven-residue peptide enters the periplasm but not the cytoplasm.
2. A periplasmic oxidase converts peptidyl-CML to peptidyl-lysine.
3. Periplasmic trypsin now has a lysine cleavage site.
4. Smaller peptide fragments enter the cytoplasm.
5. Intracellular proteolysis releases lysine and rescues the lysine auxotroph.

The method makes very large library sizes practical, but it also creates a known selection issue: growth can improve because of catalytic activity, expression, folding, secretion, or stability. The authors explicitly observed stability-associated hits. The synthetic analysis shows why biochemical secondary screening is indispensable.

![Synthetic growth selection](results/figures/05_synthetic_growth_selection.png)

## 7. What is genuinely new

The strongest novelty is not simply “an enzyme lowers an AGE antibody signal.” It is the combination of:

- restoration of native lysine rather than trapping a precursor;
- activity on protein-bound CML;
- broad site coverage measured by proteomics;
- activity on endogenous, decades-old human tissue CML;
- a generalizable engineering platform for damage-repair enzymes.

The paper shifts the conceptual boundary from “stable age-associated modification” to “potential enzymatic repair substrate.”

## 8. What remains unproven

The paper does not yet demonstrate:

- restored collagen elasticity, arterial compliance, lens transparency, or skin mechanics;
- reduced RAGE binding or NF-kB signaling after repair;
- activity in intact living tissue with realistic diffusion barriers;
- systemic or local pharmacokinetics;
- tolerable immunogenicity of a bacterial enzyme;
- absence of important off-target oxidation, including protein N-terminal carboxymethylation;
- safe local handling of hydrogen peroxide and glyoxylate during high-dose repair;
- efficacy in an animal or human intervention.

The human-tissue experiments also maximize access: soluble lens protein, homogenized material, or thin fixed sections. The translational challenge is therefore less “can the chemistry happen?” and more “can enough enzyme reach the right sites in living tissue without creating a new problem?”

## 9. Data-release audit

Available and used:

- Source Data workbook with raw enzyme kinetics, ELISA, processed proteomics, and histology-region values.
- Supplementary PDF with kinetic parameter tables and experimental controls.
- BSA sequence P02769 and structure 4F5S.

Not available as analysis-ready raw data:

- the 44,783 per-structure screening table and PyMOL atom-count results;
- colony-level library sequencing and growth measurements;
- original whole-slide histology files and ROI masks;
- raw mass spectra at the time of assembly.

The article reports PRIDE accession `{PRIDE_ACCESSION}`. On 2026-07-16, both PRIDE v2 and v3 project endpoints returned that the accession was not in the database, likely reflecting a release/indexing delay immediately after publication. The code uses the processed proteomics values in the Source Data workbook and is structured so raw-spectrum reprocessing can be added later.

## 10. Best next computational analyses

If the raw PRIDE project becomes accessible, the highest-value extension is an independent search and quantification pipeline:

1. Convert vendor raw files to mzML.
2. Search BSA with Glu-C specificity and variable CML (+58.005 Da), methionine/tryptophan oxidation, and fixed cysteine carbamidomethylation.
3. Apply peptide-spectrum-match and site-localization false-discovery control.
4. Recalculate modified/(modified + unmodified) peak-area fractions per lysine.
5. Compare active versus inactive enzyme with peptide-level uncertainty rather than only site means.
6. Test whether resistant sites are explained by missing peptides, ionization, occupancy, or true catalytic resistance.

For translation, the most informative computational-experimental loop would connect chemical repair to function:

- measure CML removal and RAGE binding on the same samples;
- model enzyme diffusion and binding in intact collagen-rich ECM;
- quantify local peroxide production versus catalase/peroxidase capacity;
- map immunogenic epitopes and design de-immunized variants;
- evaluate whether repairing a small set of pathogenic “hotspot” lysines is sufficient.

## Bottom line

The computational reconstruction supports the paper's main narrow claim: CML, a stable protein modification associated with aging, can be enzymatically converted back to lysine on model proteins and in ex vivo human tissue samples. The released quantitative data are internally coherent and reproduce the main reported effect sizes.

The reconstruction also sharpens the boundary of the claim. This is a convincing molecular repair proof of concept. It is not yet evidence that an organism, organ, or tissue function has been rejuvenated.

Primary article: {PAPER_URL}
"""
    report_path = ROOT / "REPORT.md"
    report_path.write_text(text)
    print(f"Wrote {report_path}")


if __name__ == "__main__":
    main()
