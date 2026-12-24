"""SPR affinity ranking validation: Spearman rho, bootstrap CIs, selection-bias simulation, and stratified design."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Sequence

import numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score

GAS_CONSTANT_KCAL: float = 0.00198720425864083  # kcal / (mol * K)


def kd_nm_to_delta_g(kd_nm: float, temp_k: float = 298.15) -> float:
    """Convert equilibrium dissociation constant Kd (nM) to Gibbs binding free energy (kcal/mol)."""
    if kd_nm <= 0.0:
        raise ValueError(f"Kd must be positive, got {kd_nm}")
    kd_molar = kd_nm * 1e-9
    return float(GAS_CONSTANT_KCAL * temp_k * math.log(kd_molar))


@dataclass(frozen=True)
class RankValidationSummary:
    """Statistical evaluation of a scoring metric against experimental SPR Kd values."""

    metric_name: str
    n_candidates: int
    spearman_rho: float
    spearman_p_value: float
    spearman_ci95_low: float
    spearman_ci95_high: float
    permutation_p_value: float
    kendall_tau: float
    pearson_r_log10kd: float
    roc_auc_strong_binder: float | None
    top5_hit_enrichment: float | None

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


def evaluate_ranking_against_spr(
    scores: Sequence[float],
    kd_nm_values: Sequence[float],
    metric_name: str = "score",
    strong_binder_cutoff_nm: float = 50.0,
    n_bootstrap: int = 2000,
    n_permutations: int = 2000,
    seed: int = 42,
) -> RankValidationSummary:
    """Evaluate monotonic rank correlation against SPR Kd (higher score should predict lower Kd -> negative rho with Kd)."""
    x = np.asarray(scores, dtype=float)
    y_kd = np.asarray(kd_nm_values, dtype=float)
    if x.shape != y_kd.shape:
        raise ValueError("scores and kd_nm_values must have equal length.")
    mask = np.isfinite(x) & np.isfinite(y_kd) & (y_kd > 0)
    x = x[mask]
    y_kd = y_kd[mask]
    n = int(x.size)
    if n < 4:
        raise ValueError(f"At least 4 valid quantitative Kd pairs required for Spearman evaluation; got {n}.")

    # Align direction so higher pKd (-log10(Kd_M)) corresponds positively with higher computational confidence
    y_pkd = -np.log10(y_kd * 1e-9)
    rho_res = stats.spearmanr(x, y_pkd)
    rho = float(rho_res.statistic)
    sp_p = float(rho_res.pvalue)
    tau = float(stats.kendalltau(x, y_pkd).statistic)
    pearson_r = float(stats.pearsonr(x, y_pkd).statistic) if np.std(x) > 0 and np.std(y_pkd) > 0 else 0.0

    rng = np.random.default_rng(seed)

    def _fast_spearman(a: np.ndarray, b: np.ndarray) -> float:
        ra = stats.rankdata(a) - 0.5 * (a.size + 1.0)
        rb = stats.rankdata(b) - 0.5 * (b.size + 1.0)
        denom = math.sqrt(float(np.dot(ra, ra) * np.dot(rb, rb)))
        return float(np.dot(ra, rb) / denom) if denom > 0.0 else 0.0

    boot_rhos: list[float] = []
    for _ in range(n_bootstrap):
        idx = rng.integers(0, n, size=n)
        if np.unique(x[idx]).size < 2 or np.unique(y_pkd[idx]).size < 2:
            continue
        boot_rhos.append(_fast_spearman(x[idx], y_pkd[idx]))
    ci_low, ci_high = (
        (float(np.percentile(boot_rhos, 2.5)), float(np.percentile(boot_rhos, 97.5)))
        if boot_rhos
        else (rho, rho)
    )

    abs_obs = abs(rho)
    # Permuting y preserves exact tie structure; centered rankdata computes identical Spearman rho vectorized
    rx_c = stats.rankdata(x) - np.mean(stats.rankdata(x))
    ry_base = stats.rankdata(y_pkd) - np.mean(stats.rankdata(y_pkd))
    denom_perm = math.sqrt(float(np.dot(rx_c, rx_c) * np.dot(ry_base, ry_base)))
    if denom_perm > 0.0:
        exceed = 0
        for _ in range(n_permutations):
            r_perm = float(np.dot(rx_c, rng.permutation(ry_base)) / denom_perm)
            if abs(r_perm) >= abs_obs - 1e-12:
                exceed += 1
    else:
        exceed = n_permutations
    perm_p = float((exceed + 1) / (n_permutations + 1))

    y_bin = (y_kd <= strong_binder_cutoff_nm).astype(int)
    if 0 < int(np.sum(y_bin)) < n:
        auc = round(float(roc_auc_score(y_bin, x)), 4)
        k = min(5, n)
        top_k_idx = np.argsort(-x)[:k]
        base_rate = float(np.mean(y_bin))
        top_rate = float(np.mean(y_bin[top_k_idx]))
        enrich = round(top_rate / base_rate, 3) if base_rate > 0 else None
    else:
        auc = None
        enrich = None

    return RankValidationSummary(
        metric_name=metric_name,
        n_candidates=n,
        spearman_rho=round(rho, 4),
        spearman_p_value=float(f"{sp_p:.3e}"),
        spearman_ci95_low=round(ci_low, 4),
        spearman_ci95_high=round(ci_high, 4),
        permutation_p_value=round(perm_p, 5),
        kendall_tau=round(tau, 4),
        pearson_r_log10kd=round(pearson_r, 4),
        roc_auc_strong_binder=auc,
        top5_hit_enrichment=enrich,
    )


def select_stratified_spr_panel(
    candidates: Sequence[dict[str, object]],
    quotas: dict[str, int],
    rank_key: str = "mdm2_biophys_prior",
) -> list[dict[str, object]]:
    """Select an unbiased wet-lab synthesis panel enforcing quotas across High, Medium, GrayZone, and Controls."""
    by_stratum: dict[str, list[dict[str, object]]] = {}
    for row in candidates:
        by_stratum.setdefault(str(row["stratum"]), []).append(dict(row))

    selected: list[dict[str, object]] = []
    seen_ids: set[str] = set()
    for stratum, quota in quotas.items():
        pool = by_stratum.get(stratum, [])
        # Sort within each stratum deterministically by rank_key (ascending for Negative controls, descending otherwise)
        reverse = "Negative" not in stratum and "Weak" not in stratum
        pool_sorted = sorted(pool, key=lambda r: float(r.get(rank_key, 0.0) or 0.0), reverse=reverse)
        for item in pool_sorted[:quota]:
            pid = str(item["peptide_id"])
            if pid not in seen_ids:
                item["selected_stratum_quota"] = stratum
                selected.append(item)
                seen_ids.add(pid)
    return selected


def simulate_selection_bias_and_power(
    true_pop_rho: float = 0.72,
    sample_sizes: Sequence[int] = (10, 15, 20, 24, 32),
    top_fraction_truncation: float = 0.30,
    n_mc: int = 1000,
    seed: int = 42,
) -> list[dict[str, object]]:
    """Monte Carlo simulation demonstrating how top-k selection bias crushes Spearman rho and power.

    Compares (A) Stratified Sampling across full design space vs (B) Range-Restricted Top-30% sampling
    from the exact same underlying bivariate normal affinity vs AI-score population.
    """
    rng = np.random.default_rng(seed)
    # Match underlying Pearson r -> desired population Spearman rho (~ 6/pi * arcsin(r/2))
    r_latent = float(np.clip(2.0 * math.sin(math.pi * true_pop_rho / 6.0), -0.98, 0.98))
    chol = np.array([[1.0, 0.0], [r_latent, math.sqrt(1.0 - r_latent * r_latent)]])
    pop_size = 120

    def _spearman_continuous(x_arr: np.ndarray, y_arr: np.ndarray, inv_denom: float) -> float:
        rx = np.empty(x_arr.size, dtype=float)
        ry = np.empty(y_arr.size, dtype=float)
        rx[np.argsort(x_arr)] = np.arange(x_arr.size, dtype=float)
        ry[np.argsort(y_arr)] = np.arange(y_arr.size, dtype=float)
        diff = rx - ry
        return float(1.0 - float(np.dot(diff, diff)) * inv_denom)

    results: list[dict[str, object]] = []
    for n in sample_sizes:
        inv_denom = 6.0 / (n * (n * n - 1.0))
        t_crit = float(stats.t.ppf(0.975, df=max(n - 2, 1)))
        r_crit = math.sqrt((t_crit * t_crit) / (max(n - 2, 1) + t_crit * t_crit))

        strat_rhos = np.empty(n_mc, dtype=float)
        trunc_rhos = np.empty(n_mc, dtype=float)
        strat_sig = 0
        trunc_sig = 0

        # Pre-generate standard normal draws and apply Cholesky transform in one vectorized pass
        pops = rng.standard_normal((n_mc, pop_size, 2)) @ chol.T
        cutoff_count = max(n + 2, int(round(pop_size * top_fraction_truncation)))
        per_bin = max(1, n // 4)
        bin_slices = (slice(0, 30), slice(30, 60), slice(60, 90), slice(90, 120))

        for m in range(n_mc):
            pop = pops[m]
            order = np.argsort(pop[:, 0])
            strat_idx: list[int] = []
            for sl in bin_slices:
                b = order[sl]
                chosen = rng.choice(b, size=min(per_bin, len(b)), replace=False)
                strat_idx.extend(chosen.tolist())
            while len(strat_idx) < n:
                rem = list(set(range(pop_size)) - set(strat_idx))
                strat_idx.append(int(rng.choice(rem)))
            s_sample = pop[strat_idx[:n]]
            r_s = _spearman_continuous(s_sample[:, 0], s_sample[:, 1], inv_denom)
            strat_rhos[m] = r_s
            if r_s > r_crit:
                strat_sig += 1

            top_pool = order[-cutoff_count:]
            trunc_idx = rng.choice(top_pool, size=n, replace=False)
            t_sample = pop[trunc_idx]
            r_t = _spearman_continuous(t_sample[:, 0], t_sample[:, 1], inv_denom)
            trunc_rhos[m] = r_t
            if r_t > r_crit:
                trunc_sig += 1

        results.append(
            {
                "n_candidates": int(n),
                "true_population_rho": round(true_pop_rho, 3),
                "stratified_mean_rho": round(float(np.mean(strat_rhos)), 4),
                "stratified_iqr_rho": round(float(np.percentile(strat_rhos, 75) - np.percentile(strat_rhos, 25)), 4),
                "stratified_power_alpha05": round(strat_sig / n_mc, 4),
                "top_restricted_mean_rho": round(float(np.mean(trunc_rhos)), 4),
                "top_restricted_iqr_rho": round(float(np.percentile(trunc_rhos, 75) - np.percentile(trunc_rhos, 25)), 4),
                "top_restricted_power_alpha05": round(trunc_sig / n_mc, 4),
                "attenuation_loss_rho": round(float(np.mean(strat_rhos) - np.mean(trunc_rhos)), 4),
            }
        )
    return results


def qc_spr_kinetics(
    kd_nm: float,
    ka_m_per_s: float,
    kd_off_per_s: float,
    rmax_ru: float,
    theoretical_rmax_ru: float,
    hill_slope: float = 1.0,
) -> dict[str, object]:
    """Flag common SPR kinetic artifacts: mass transport limitation, solubility curvature, and fast off-rate."""
    flags: list[str] = []
    if ka_m_per_s > 1e7 or rmax_ru > 1.25 * theoretical_rmax_ru:
        flags.append("MASS_TRANSPORT_OR_SUPERSTOICHIOMETRIC_BINDING")
    if kd_off_per_s > 0.5:
        flags.append("RAPID_DISSOCIATION_STEADY_STATE_FIT_RECOMMENDED")
    if not 0.7 <= hill_slope <= 1.4:
        flags.append("SOLUBILITY_AGGREGATION_OR_MULTISITE_HILL_ANOMALY")
    kinetic_kd_nm = (kd_off_per_s / ka_m_per_s) * 1e9 if ka_m_per_s > 0 else float("inf")
    ratio = kinetic_kd_nm / kd_nm if kd_nm > 0 else float("inf")
    if not 0.5 <= ratio <= 2.0:
        flags.append("STEADY_STATE_VS_KINETIC_KD_DISCREPANCY")
    return {
        "kinetic_kd_nm": round(kinetic_kd_nm, 3),
        "steady_state_kd_nm": round(kd_nm, 3),
        "kd_agreement_ratio": round(ratio, 3),
        "qc_pass": len(flags) == 0,
        "qc_flags": flags,
    }
