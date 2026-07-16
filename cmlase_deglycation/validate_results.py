from __future__ import annotations

import json

from common import METRICS_PATH


def main() -> None:
    metrics = json.loads(METRICS_PATH.read_text())
    kinetics = metrics["kinetics_and_evolution"]
    protein = metrics["protein_repair"]
    tissue = metrics["tissue_repair"]
    scaffold = metrics["scaffold_discovery"]

    for fit in kinetics["michaelis_menten_refits"]:
        if fit["published_km_mM"] is not None:
            relative_error = abs(fit["km_mM"] - fit["published_km_mM"]) / fit[
                "published_km_mM"
            ]
            assert relative_error < 0.03, (fit, relative_error)
    assert kinetics["source_vs_refit_velocity_correlation"] > 0.99
    assert protein["sites_total"] == 33
    assert protein["sites_considered_repaired_ge5_percent"] == 30
    assert protein["sites_repair_gt_50_percent"] == 21
    assert protein["sites_repair_gt_90_percent"] == 7
    assert sorted(protein["sites_repair_lt_5_percent"]) == [131, 504, 573]
    assert abs(protein["released_bfactor_spearman_r"] - 0.3695) < 0.002
    assert 0.40 < tissue["lens_lc_ms"]["reduction_fraction"] < 0.55
    assert 0.70 < tissue["lens_elisa"]["reduction_fraction"] < 0.85
    assert 0.55 < tissue["artery_75_year"]["reduction_vs_inactive_fraction"] < 0.75
    assert scaffold["synthetic_screen_candidates_n"] == 44_783

    print("Validation passed: key paper-level counts, fits, and effects reproduced.")


if __name__ == "__main__":
    main()
