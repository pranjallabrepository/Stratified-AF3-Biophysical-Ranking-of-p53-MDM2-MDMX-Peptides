"""Unit tests for SPR Spearman rank correlation, stratified panel selection, bias simulator, and kinetic QC."""

from __future__ import annotations

import numpy as np

from p53_mdm2_af3.spr_evaluation import (
    evaluate_ranking_against_spr,
    kd_nm_to_delta_g,
    qc_spr_kinetics,
    select_stratified_spr_panel,
    simulate_selection_bias_and_power,
)
from p53_mdm2_af3.variant_designer import build_curated_library


def test_delta_g_conversion_and_monotonic_spearman() -> None:
    assert kd_nm_to_delta_g(1.0) < kd_nm_to_delta_g(100.0)
    scores = [0.92, 0.85, 0.72, 0.61, 0.48, 0.31]
    kds = [2.5, 9.0, 45.0, 180.0, 950.0, 12000.0]
    res = evaluate_ranking_against_spr(scores, kds, strong_binder_cutoff_nm=50.0, n_bootstrap=300, n_permutations=300)
    assert abs(res.spearman_rho - 1.0) < 1e-6
    assert res.roc_auc_strong_binder == 1.0
    assert res.spearman_ci95_low > 0.5


def test_selection_bias_simulation_quantifies_attenuation() -> None:
    rows = simulate_selection_bias_and_power(true_pop_rho=0.75, sample_sizes=(12, 24), n_mc=300, seed=123)
    for r in rows:
        # Top-restricted sampling consistently shrinks observed Spearman rho and statistical power
        assert r["stratified_mean_rho"] > r["top_restricted_mean_rho"]
        assert r["stratified_power_alpha05"] > r["top_restricted_power_alpha05"]


def test_stratified_panel_and_spr_qc() -> None:
    lib = [v.to_dict() for v in build_curated_library()]
    quotas = {"Anchor_Strong": 2, "Anchor_Moderate": 2, "Designed_High": 5, "Designed_Medium": 4, "Designed_GrayZone": 4, "Control_Negative": 2}
    panel = select_stratified_spr_panel(lib, quotas=quotas)
    assert len(panel) == 19
    assert len({p["peptide_id"] for p in panel}) == 19

    qc_good = qc_spr_kinetics(kd_nm=10.0, ka_m_per_s=1e6, kd_off_per_s=0.01, rmax_ru=25.0, theoretical_rmax_ru=25.0)
    assert qc_good["qc_pass"]
    qc_bad = qc_spr_kinetics(kd_nm=10.0, ka_m_per_s=5e7, kd_off_per_s=1.2, rmax_ru=45.0, theoretical_rmax_ru=25.0, hill_slope=1.8)
    assert not qc_bad["qc_pass"] and len(qc_bad["qc_flags"]) >= 3
