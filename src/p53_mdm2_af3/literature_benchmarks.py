"""Verified peer-reviewed uniform SPR (Li et al., JMB 2010) and ITC (Higbee et al., JMB 2024) datasets.

All Kd, delta-G, and entropic (-T*dS) values in this module are transcribed strictly from published tables:
1. Li et al. (2010), J. Mol. Biol. 398(2):200-213 (PMC2856455, PMID: 20226197), Tables 1 & 3:
   Uniform competition SPR assay against synthetic MDM2(25-109) and MDMX(24-108) across 17 PMI and
   18 p53(17-28) alanine-scan / truncation analogs (all uncapped linear peptides; 33 quantified Kd pairs
   and 2 core-triad knockouts >375,000 nM).
2. Higbee et al. (2024), J. Mol. Biol. 436(13):168626 (PMC12624572, PMID: 38810774), Table 1:
   ITC thermodynamics (298.15 K) comparing WT vs P27A across MDM2(17-125), MDM2(25-109), and MDMX(23-111).
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Final

from scipy import stats

from .biophysics import score_peptide_biophysics
from .spr_evaluation import RankValidationSummary, evaluate_ranking_against_spr, kd_nm_to_delta_g


@dataclass(frozen=True)
class UniformSPREntry:
    """Single peptide entry from Li et al., J. Mol. Biol. 2010 (PMC2856455)."""

    peptide_id: str
    family: str  # "PMI" or "p53_17_28"
    category: str  # "WT", "Ala_Scan", or "Truncation"
    sequence: str
    mdm2_kd_nm: float | None
    mdmx_kd_nm: float | None
    is_measurable_both: bool
    kd_limit_note: str
    citation: str = "Li et al., J. Mol. Biol. 2010;398(2):200-213 (PMC2856455)"


LI2010_UNIFORM_SPR_DATASET: Final[tuple[UniformSPREntry, ...]] = (
    # --- Table 1: PMI (TSFAEYWNLLSP) Alanine Scan & Truncations vs MDM2(25-109) & MDMX(24-108) ---
    UniformSPREntry("PMI_WT", "PMI", "WT", "TSFAEYWNLLSP", 3.2, 8.5, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_T1A", "PMI", "Ala_Scan", "ASFAEYWNLLSP", 6.2, 16.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_S2A", "PMI", "Ala_Scan", "TAFAEYWNLLSP", 27.0, 37.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_F3A", "PMI", "Ala_Scan", "TSAAEYWNLLSP", 38000.0, 120000.0, True, "Exact SPR Table 1 (Triad P1 knockout)"),
    UniformSPREntry("PMI_E5A", "PMI", "Ala_Scan", "TSFAAYWNLLSP", 21.0, 67.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_Y6A", "PMI", "Ala_Scan", "TSFAEAWNLLSP", 610.0, 670.0, True, "Exact SPR Table 1 (L22/Y6 position)"),
    UniformSPREntry("PMI_W7A", "PMI", "Ala_Scan", "TSFAEYANLLSP", 160000.0, 230000.0, True, "Exact SPR Table 1 (Triad P2 knockout)"),
    UniformSPREntry("PMI_N8A", "PMI", "Ala_Scan", "TSFAEYWALLSP", 0.49, 2.4, True, "Exact SPR Table 1 (1.95 A crystal; non-contact helix stabilization)"),
    UniformSPREntry("PMI_L9A", "PMI", "Ala_Scan", "TSFAEYWNALSP", 2.4, 9.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_L10A", "PMI", "Ala_Scan", "TSFAEYWNLASP", 890.0, 430.0, True, "Exact SPR Table 1 (MDMX-preferring inversion)"),
    UniformSPREntry("PMI_S11A", "PMI", "Ala_Scan", "TSFAEYWNLLAP", 3.9, 11.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_P12A", "PMI", "Ala_Scan", "TSFAEYWNLLSA", 2.1, 14.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_1_10", "PMI", "Truncation", "TSFAEYWNLL", 8.6, 29.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_2_10", "PMI", "Truncation", "SFAEYWNLL", 170.0, 670.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_3_10", "PMI", "Truncation", "FAEYWNLL", 8900.0, 44000.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_3_11", "PMI", "Truncation", "FAEYWNLLS", 14000.0, 37000.0, True, "Exact SPR Table 1"),
    UniformSPREntry("PMI_3_12", "PMI", "Truncation", "FAEYWNLLSP", 6500.0, 8800.0, True, "Exact SPR Table 1"),
    # --- Table 3: p53(17-28) (ETFSDLWKLLPE) Alanine Scan & Truncations vs MDM2(25-109) & MDMX(24-108) ---
    UniformSPREntry("p53_17_28_WT", "p53_17_28", "WT", "ETFSDLWKLLPE", 440.0, 640.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_E17A", "p53_17_28", "Ala_Scan", "ATFSDLWKLLPE", 560.0, 680.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_T18A", "p53_17_28", "Ala_Scan", "EAFSDLWKLLPE", 1200.0, 2300.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_F19A", "p53_17_28", "Ala_Scan", "ETASDLWKLLPE", None, None, False, ">375000 nM (below SPR quantifiable limit)"),
    UniformSPREntry("p53_S20A", "p53_17_28", "Ala_Scan", "ETFADLWKLLPE", 210.0, 310.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_D21A", "p53_17_28", "Ala_Scan", "ETFSALWKLLPE", 830.0, 1100.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_L22A", "p53_17_28", "Ala_Scan", "ETFSDAWKLLPE", 5000.0, 9000.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_W23A", "p53_17_28", "Ala_Scan", "ETFSDLAKLLPE", None, None, False, ">375000 nM (below SPR quantifiable limit)"),
    UniformSPREntry("p53_K24A", "p53_17_28", "Ala_Scan", "ETFSDLWALLPE", 230.0, 490.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_L25A", "p53_17_28", "Ala_Scan", "ETFSDLWKALPE", 730.0, 690.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_L26A", "p53_17_28", "Ala_Scan", "ETFSDLWKLAPE", 27000.0, 66000.0, True, "Exact SPR Table 3 (Triad P3 knockout)"),
    UniformSPREntry("p53_P27A", "p53_17_28", "Ala_Scan", "ETFSDLWKLLAE", 51.0, 240.0, True, "Exact SPR Table 3 (Pro27 helical relief)"),
    UniformSPREntry("p53_E28A", "p53_17_28", "Ala_Scan", "ETFSDLWKLLPA", 240.0, 330.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_17_26", "p53_17_28", "Truncation", "ETFSDLWKLL", 75.0, 390.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_18_26", "p53_17_28", "Truncation", "TFSDLWKLL", 1000.0, 2400.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_19_26", "p53_17_28", "Truncation", "FSDLWKLL", 35000.0, 130000.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_19_27", "p53_17_28", "Truncation", "FSDLWKLLP", 140000.0, 160000.0, True, "Exact SPR Table 3"),
    UniformSPREntry("p53_19_28", "p53_17_28", "Truncation", "FSDLWKLLPE", 120000.0, 190000.0, True, "Exact SPR Table 3"),
)


@dataclass(frozen=True)
class ITCThermodynamicsEntry:
    """Verified ITC comparison across MDM2 lid and MDMX construct boundaries (Higbee et al., JMB 2024)."""

    peptide_label: str
    peptide_span: str
    sequence: str
    variant: str
    receptor_construct: str
    kd_nm: float
    delta_g_kcal_mol: float | None
    minus_t_delta_s_kcal_mol: float | None
    minus_t_delta_delta_s_vs_wt: float | None
    citation: str = "Higbee et al., J. Mol. Biol. 2024;436(13):168626 (PMC12624572)"

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


HIGBEE2024_ITC_DATASET: Final[tuple[ITCThermodynamicsEntry, ...]] = (
    ITCThermodynamicsEntry(
        "p53_16_29_WT", "16-29", "QETFSDLWKLLPEN", "WT", "MDM2(17-125)",
        356.0, -8.80, 6.41, 0.0,
    ),
    ITCThermodynamicsEntry(
        "p53_16_29_P27A", "16-29", "QETFSDLWKLLAEN", "P27A", "MDM2(17-125)",
        15.85, -10.65, 3.62, -2.79,
    ),
    ITCThermodynamicsEntry(
        "p53_16_29_WT", "16-29", "QETFSDLWKLLPEN", "WT", "MDMX(23-111)",
        121.0, -9.44, None, 0.0,
    ),
    ITCThermodynamicsEntry(
        "p53_16_29_P27A", "16-29", "QETFSDLWKLLAEN", "P27A", "MDMX(23-111)",
        36.0, -10.15, None, -2.53,
    ),
    ITCThermodynamicsEntry(
        "p53_17_35_WT", "17-35", "ETFSDLWKLLPENNVLSPL", "WT", "MDM2(17-125)",
        169.0, None, None, None,
    ),
    ITCThermodynamicsEntry(
        "p53_17_35_P27A", "17-35", "ETFSDLWKLLAENNVLSPL", "P27A", "MDM2(17-125)",
        6.70, None, None, None,
    ),
    ITCThermodynamicsEntry(
        "p53_17_35_WT", "17-35", "ETFSDLWKLLPENNVLSPL", "WT", "MDM2(25-109)",
        90.0, None, None, None,
    ),
    ITCThermodynamicsEntry(
        "p53_17_35_P27A", "17-35", "ETFSDLWKLLAENNVLSPL", "P27A", "MDM2(25-109)",
        6.11, None, None, None,
    ),
    ITCThermodynamicsEntry(
        "p53_17_35_WT", "17-35", "ETFSDLWKLLPENNVLSPL", "WT", "MDMX(23-111)",
        15.2, None, None, None,
    ),
    ITCThermodynamicsEntry(
        "p53_17_35_P27A", "17-35", "ETFSDLWKLLAENNVLSPL", "P27A", "MDMX(23-111)",
        3.65, None, None, None,
    ),
)


def score_li2010_dataset(censored_limit_nm: float = 500_000.0) -> list[dict[str, object]]:
    """Compute biophysical features and thermodynamic free energies for all 35 Li et al. (2010) peptides."""
    rows: list[dict[str, object]] = []
    for entry in LI2010_UNIFORM_SPR_DATASET:
        bio = score_peptide_biophysics(entry.sequence).to_dict()
        bio.pop("sequence", None)
        mdm2_eff = entry.mdm2_kd_nm if entry.mdm2_kd_nm is not None else censored_limit_nm
        mdmx_eff = entry.mdmx_kd_nm if entry.mdmx_kd_nm is not None else censored_limit_nm
        mdm2_dg = kd_nm_to_delta_g(mdm2_eff)
        mdmx_dg = kd_nm_to_delta_g(mdmx_eff)
        row: dict[str, object] = {
            "peptide_id": entry.peptide_id,
            "family": entry.family,
            "category": entry.category,
            "sequence": entry.sequence,
            "mdm2_kd_nm": entry.mdm2_kd_nm,
            "mdmx_kd_nm": entry.mdmx_kd_nm,
            "is_measurable_both": entry.is_measurable_both,
            "mdm2_kd_censored_nm": mdm2_eff,
            "mdmx_kd_censored_nm": mdmx_eff,
            "mdm2_pkd": round(-math.log10(mdm2_eff * 1e-9), 4),
            "mdmx_pkd": round(-math.log10(mdmx_eff * 1e-9), 4),
            "mdm2_delta_g_kcal_mol": round(mdm2_dg, 3),
            "mdmx_delta_g_kcal_mol": round(mdmx_dg, 3),
            "ddg_mdmx_minus_mdm2_kcal": round(mdmx_dg - mdm2_dg, 3),
            "kd_limit_note": entry.kd_limit_note,
            **bio,
        }
        rows.append(row)
    return rows


def evaluate_li2010_spr_benchmarks(
    n_bootstrap: int = 2000,
    n_permutations: int = 2000,
    seed: int = 42,
) -> dict[str, object]:
    """Run quantitative ranking evaluation across Li et al. (2010) 33 quantified (and 35 total) peptides."""
    rows = score_li2010_dataset()
    quant = [r for r in rows if bool(r["is_measurable_both"])]

    evaluations: dict[str, dict[str, object]] = {}

    def _add_eval(key: str, subset: list[dict[str, object]], score_col: str, kd_col: str, cutoff_nm: float = 50.0) -> None:
        summary: RankValidationSummary = evaluate_ranking_against_spr(
            [float(r[score_col]) for r in subset],
            [float(r[kd_col]) for r in subset],
            metric_name=key,
            strong_binder_cutoff_nm=cutoff_nm,
            n_bootstrap=n_bootstrap,
            n_permutations=n_permutations,
            seed=seed,
        )
        evaluations[key] = summary.to_dict()

    # Full 33 quantified peptides (exact numerical SPR values)
    _add_eval("li2010_quant33_mdm2_biophys_prior_le50nm", quant, "mdm2_biophys_prior", "mdm2_kd_nm", 50.0)
    _add_eval("li2010_quant33_mdm2_biophys_prior_le500nm", quant, "mdm2_biophys_prior", "mdm2_kd_nm", 500.0)
    _add_eval("li2010_quant33_mdmx_biophys_prior_le50nm", quant, "mdmx_biophys_prior", "mdmx_kd_nm", 50.0)
    _add_eval("li2010_quant33_mdm2_triad_score", quant, "triad_anchor_score", "mdm2_kd_nm", 50.0)
    _add_eval("li2010_quant33_mdm2_helix_score", quant, "helix_propensity_score", "mdm2_kd_nm", 50.0)

    # Full 35 peptides (including F19A/W23A censored at 500,000 nM)
    _add_eval("li2010_all35_censored_mdm2_biophys_prior", rows, "mdm2_biophys_prior", "mdm2_kd_censored_nm", 50.0)
    _add_eval("li2010_all35_censored_mdmx_biophys_prior", rows, "mdmx_biophys_prior", "mdmx_kd_censored_nm", 50.0)

    # Subgroup splits on quantified cohort
    pmi_q = [r for r in quant if r["family"] == "PMI"]
    p53_q = [r for r in quant if r["family"] == "p53_17_28"]
    p53_all = [r for r in rows if r["family"] == "p53_17_28"]
    ala_q = [r for r in quant if r["category"] in {"WT", "Ala_Scan"}]
    ala_all = [r for r in rows if r["category"] in {"WT", "Ala_Scan"}]
    trunc_q = [r for r in quant if r["category"] in {"WT", "Truncation"}]
    _add_eval("li2010_pmi_17_mdm2", pmi_q, "mdm2_biophys_prior", "mdm2_kd_nm", 50.0)
    _add_eval("li2010_p53_16_quant_mdm2", p53_q, "mdm2_biophys_prior", "mdm2_kd_nm", 500.0)
    _add_eval("li2010_p53_18_censored_mdm2", p53_all, "mdm2_biophys_prior", "mdm2_kd_censored_nm", 500.0)
    _add_eval("li2010_ala_scan_23_quant_mdm2", ala_q, "mdm2_biophys_prior", "mdm2_kd_nm", 50.0)
    _add_eval("li2010_ala_scan_25_censored_mdm2", ala_all, "mdm2_biophys_prior", "mdm2_kd_censored_nm", 50.0)
    _add_eval("li2010_truncations_12_with_wt_mdm2", trunc_q, "mdm2_biophys_prior", "mdm2_kd_nm", 500.0)

    # Cross-paralog correlation across all 33 quantified peptides (MDM2 pKd vs MDMX pKd)
    mdm2_pkd = [float(r["mdm2_pkd"]) for r in quant]
    mdmx_pkd = [float(r["mdmx_pkd"]) for r in quant]
    paralog_rho = stats.spearmanr(mdm2_pkd, mdmx_pkd)
    paralog_r = stats.pearsonr(mdm2_pkd, mdmx_pkd)

    return {
        "dataset_total_peptides": len(rows),
        "dataset_quantified_peptides": len(quant),
        "evaluations": evaluations,
        "paralog_mdm2_vs_mdmx_quant33": {
            "spearman_rho": round(float(paralog_rho.statistic), 4),
            "spearman_p_value": float(f"{float(paralog_rho.pvalue):.3e}"),
            "pearson_r_pkd": round(float(paralog_r.statistic), 4),
            "pearson_p_value": float(f"{float(paralog_r.pvalue):.3e}"),
        },
        "higbee2024_itc_rows": len(HIGBEE2024_ITC_DATASET),
    }
