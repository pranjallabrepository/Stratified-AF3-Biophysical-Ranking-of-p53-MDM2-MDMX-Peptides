"""Unit tests for Li et al. (2010) 35-peptide uniform SPR dataset and Higbee et al. (2024) ITC thermodynamics."""

from __future__ import annotations

from p53_mdm2_af3.literature_benchmarks import (
    HIGBEE2024_ITC_DATASET,
    LI2010_UNIFORM_SPR_DATASET,
    evaluate_li2010_spr_benchmarks,
    score_li2010_dataset,
)


def test_li2010_dataset_integrity_and_sequence_lengths() -> None:
    assert len(LI2010_UNIFORM_SPR_DATASET) == 35
    quant = [e for e in LI2010_UNIFORM_SPR_DATASET if e.is_measurable_both]
    assert len(quant) == 33
    non_quant = [e.peptide_id for e in LI2010_UNIFORM_SPR_DATASET if not e.is_measurable_both]
    assert set(non_quant) == {"p53_F19A", "p53_W23A"}

    by_id = {e.peptide_id: e for e in LI2010_UNIFORM_SPR_DATASET}
    assert by_id["PMI_N8A"].sequence == "TSFAEYWALLSP"
    assert by_id["PMI_N8A"].mdm2_kd_nm == 0.49
    assert by_id["p53_P27A"].mdm2_kd_nm == 51.0
    assert by_id["PMI_L10A"].mdmx_kd_nm < by_id["PMI_L10A"].mdm2_kd_nm  # MDMX preference inversion


def test_li2010_spr_statistical_benchmark() -> None:
    rows = score_li2010_dataset()
    assert len(rows) == 35
    summary = evaluate_li2010_spr_benchmarks(n_bootstrap=300, n_permutations=300, seed=42)
    assert summary["dataset_total_peptides"] == 35
    assert summary["dataset_quantified_peptides"] == 33
    q33 = summary["evaluations"]["li2010_quant33_mdm2_biophys_prior_le50nm"]
    assert q33["spearman_rho"] > 0.65
    assert q33["roc_auc_strong_binder"] > 0.85
    assert summary["paralog_mdm2_vs_mdmx_quant33"]["pearson_r_pkd"] > 0.90


def test_higbee2024_itc_entries() -> None:
    assert len(HIGBEE2024_ITC_DATASET) == 10
    p27a = [x for x in HIGBEE2024_ITC_DATASET if x.peptide_label == "p53_16_29_P27A" and x.receptor_construct == "MDM2(17-125)"][0]
    assert p27a.kd_nm == 15.85
    assert p27a.minus_t_delta_delta_s_vs_wt == -2.79
