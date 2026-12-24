#!/usr/bin/env python3
"""Generate publication-quality 300 DPI PNG and vector PDF figures for the manuscript and notebook."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "manuscript" / "figures"
ANALYSIS_DIR = ROOT / "results" / "analysis"
LIB_DIR = ROOT / "results" / "library"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.4,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
    }
)


def _save_both(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.png", bbox_inches="tight", dpi=300)
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig1() -> None:
    lit_df = pd.read_csv(ANALYSIS_DIR / "literature_benchmark_biophysics.csv")
    lib_df = pd.read_csv(LIB_DIR / "p53_peptide_library.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.4), constrained_layout=True)

    # Panel A: Slide 9 AF3 Pilot ipTM & Biophysical Prior Comparison
    ax = axes[0]
    pilot_order = ["PMI", "WT_p53_15_29", "Scrambled_p53_control", "p53_3A_mutant"]
    pilot_labels = ["PMI\n(Strong, 3.4 nM)", "WT p53(15-29)\n(Mod, 140 nM)", "Scrambled\n(Neg Ctrl)", "3A Mutant\n(Neg Ctrl)"]
    pilot_df = lit_df.set_index("peptide_id").loc[pilot_order].reset_index()
    x = np.arange(len(pilot_order))
    width = 0.36
    bars_af = ax.bar(
        x - width / 2,
        pilot_df["slide9_iptm_mean"],
        width=width,
        color="#2563EB",
        label="AF3 Pilot Mean ipTM (Slide 9)",
        edgecolor="black",
        linewidth=0.6,
    )
    bars_bio = ax.bar(
        x + width / 2,
        pilot_df["mdm2_biophys_prior"],
        width=width,
        color="#0D9488",
        label="Biophysical Pharmacophore Prior",
        edgecolor="black",
        linewidth=0.6,
    )
    ax.axhline(0.80, color="#16A34A", linestyle="--", linewidth=1.0, alpha=0.8, label="High-confidence cutoff (0.80)")
    ax.axhline(0.60, color="#EA580C", linestyle=":", linewidth=1.1, alpha=0.85, label="Gray-zone lower bound (0.60)")
    for b in list(bars_af) + list(bars_bio):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.015, f"{h:.3f}", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(x)
    ax.set_xticklabels(pilot_labels)
    ax.set_ylim(0, 1.09)
    ax.set_ylabel("Confidence / Prior Score (0-1)")
    ax.set_title("A. Pilot AF3 Discrimination vs. Pharmacophore Baseline")
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    # Panel B: Library Stratification (Helix Propensity vs Triad Anchor Score)
    ax = axes[1]
    palette = {
        "Anchor_Strong": "#1D4ED8",
        "Anchor_Moderate": "#0EA5E9",
        "Designed_High": "#059669",
        "Designed_Medium": "#D97706",
        "Designed_GrayZone": "#7C3AED",
        "Control_Weak": "#DC2626",
        "Control_Negative": "#4B5563",
    }
    for stratum, grp in lib_df.groupby("stratum"):
        ax.scatter(
            grp["helix_propensity_score"],
            grp["triad_anchor_score"],
            c=palette.get(str(stratum), "#000000"),
            s=65,
            alpha=0.88,
            edgecolors="white",
            linewidth=0.7,
            label=f"{stratum} (n={len(grp)})",
        )
    highlights = ["PMI_N8A", "PMI", "WT_p53_15_29", "p53_L22Y_P27A", "p53_P27A", "p53_3A_mutant", "Scrambled_p53_control"]
    offsets = {
        "PMI_N8A": (-88, -24),
        "PMI": (-50, 22),
        "WT_p53_15_29": (-94, 8),
        "p53_L22Y_P27A": (-118, -2),
        "p53_P27A": (12, -16),
        "p53_3A_mutant": (14, 16),
        "Scrambled_p53_control": (-108, 22),
    }
    for _, row in lib_df[lib_df["peptide_id"].isin(highlights)].iterrows():
        pid = str(row["peptide_id"])
        dx, dy = offsets[pid]
        ax.annotate(
            pid,
            (row["helix_propensity_score"], row["triad_anchor_score"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.0,
            fontweight="bold",
            arrowprops={"arrowstyle": "-", "color": "#4B5563", "lw": 0.75},
        )
    ax.set_xlabel("Pace-Scholz Intrinsic a-Helix Propensity (0-1)")
    ax.set_ylabel("Triad Pocket Anchor Score (F19-W23-L26, 0-1)")
    ax.set_xlim(0.28, 0.96)
    ax.set_ylim(-0.07, 1.12)
    ax.set_title(f"B. Designed Library Biophysics ({len(lib_df)} Stratified Variants)")
    ax.legend(loc="center left", frameon=True, framealpha=0.94)

    _save_both(fig, "fig1_pilot_and_structural_rationale")


def make_fig2() -> None:
    synth_df = pd.read_csv(ANALYSIS_DIR / "synthetic_af3_interface_benchmark.csv").sort_values(
        "composite_rank_score_mean", ascending=True
    )
    bias_df = pd.read_csv(ANALYSIS_DIR / "spr_selection_bias_simulation.csv")
    grid_df = pd.read_csv(ANALYSIS_DIR / "spr_selection_bias_sensitivity_grid.csv")

    fig, axes = plt.subplots(1, 3, figsize=(17.6, 5.4), constrained_layout=True)

    # Panel A: Calibrated Synthetic AF3 Multi-Metric Interface Comparison
    ax = axes[0]
    y = np.arange(len(synth_df))
    labels = [str(n).replace("mdm2_core_17_125__", "") for n in synth_df["job_name"]]
    h = 0.24
    ax.barh(y + h, synth_df["iptm_mean"], height=h, color="#94A3B8", label="Global ipTM", edgecolor="black", lw=0.45)
    ax.barh(y, synth_df["ipsae_min_mean"], height=h, color="#2563EB", label="ipSAE_min (d0min=1 A)", edgecolor="black", lw=0.45)
    ax.barh(y - h, synth_df["pdockq2_min_mean"], height=h, color="#059669", label="pDockQ2_min", edgecolor="black", lw=0.45)
    ax.axvline(0.61, color="#2563EB", linestyle="--", lw=1.0, alpha=0.85, label="Overath ipSAE (0.61)")
    ax.axvline(0.23, color="#059669", linestyle=":", lw=1.1, alpha=0.9, label="CAPRI pDockQ2 (0.23)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(0, 1.04)
    ax.set_xlabel("Interface Confidence Score (0-1)")
    ax.set_title("A. PAE/mmCIF Scoring [Synthetic Calibration]")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.5)

    # Panel B: Selection Bias / Range Restriction Monte Carlo Simulation
    ax = axes[1]
    n_vals = bias_df["n_candidates"].values
    ax.plot(n_vals, bias_df["stratified_mean_rho"], marker="o", lw=2.1, color="#059669", label="Stratified Mean rho")
    ax.fill_between(
        n_vals,
        bias_df["stratified_mean_rho"] - bias_df["stratified_iqr_rho"] / 2,
        bias_df["stratified_mean_rho"] + bias_df["stratified_iqr_rho"] / 2,
        color="#059669",
        alpha=0.16,
    )
    ax.plot(n_vals, bias_df["top_restricted_mean_rho"], marker="s", lw=2.1, color="#DC2626", label="Top-30% Restricted rho")
    ax.fill_between(
        n_vals,
        bias_df["top_restricted_mean_rho"] - bias_df["top_restricted_iqr_rho"] / 2,
        bias_df["top_restricted_mean_rho"] + bias_df["top_restricted_iqr_rho"] / 2,
        color="#DC2626",
        alpha=0.16,
    )
    ax.axhline(bias_df["true_population_rho"].iloc[0], color="#1E293B", linestyle="--", lw=1.1, label="True pop rho = 0.72")
    ax.set_xlabel("Synthesized Cohort Size (N)")
    ax.set_ylabel("Observed Spearman rho (+/- IQR/2)")
    ax.set_ylim(-0.02, 1.06)
    ax.set_xticks(n_vals)
    ax.set_title("B. Range-Restriction Bias (2,000 Trials)")

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(n_vals, bias_df["stratified_power_alpha05"], linestyle="--", marker="^", lw=1.4, color="#047857", label="Stratified Power")
    ax2.plot(n_vals, bias_df["top_restricted_power_alpha05"], linestyle="--", marker="v", lw=1.4, color="#991B1B", label="Top-30% Power")
    ax2.set_ylabel("Power (P[p < 0.05])", color="#374151")
    ax2.set_ylim(-0.02, 1.08)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="lower right", fontsize=7.2, frameon=True, framealpha=0.94, ncol=2)

    # Panel C: Sensitivity Grid Heatmap at N = 24
    ax = axes[2]
    g24 = grid_df[grid_df["n_candidates"] == 24].copy()
    piv = g24.pivot(index="true_population_rho", columns="top_fraction_truncation", values="attenuation_loss_rho")
    piv_pwr = g24.pivot(index="true_population_rho", columns="top_fraction_truncation", values="top_restricted_power_alpha05")
    im = ax.imshow(piv.values, cmap="OrRd", aspect="auto", vmin=0.05, vmax=0.40)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Spearman Attenuation Loss (Delta rho)")
    ax.set_xticks(np.arange(len(piv.columns)))
    ax.set_xticklabels([f"Top {int(round(c*100))}%" for c in piv.columns])
    ax.set_yticks(np.arange(len(piv.index)))
    ax.set_yticklabels([f"rho={r:.2f}" for r in piv.index])
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            loss_val = piv.values[i, j]
            pwr_val = piv_pwr.values[i, j]
            txt_color = "white" if loss_val > 0.27 else "black"
            ax.text(j, i, f"-{loss_val:.3f}\n(pwr {pwr_val:.2f})", ha="center", va="center", color=txt_color, fontsize=8.3, fontweight="bold")
    ax.set_xlabel("Top-k Synthesis Truncation Cutoff")
    ax.set_ylabel("Underlying Population Correlation")
    ax.set_title("C. Sensitivity Regimes at N=24 (Loss & Power)")

    _save_both(fig, "fig2_interface_metrics_and_selection_bias")


def make_fig3() -> None:
    panel_df = pd.read_csv(LIB_DIR / "stratified_spr_panel_24.csv")
    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.5), constrained_layout=True)

    # Panel A: Dual-Target MDM2 vs MDMX Prioritization Across the 24-Peptide SPR Panel
    ax = axes[0]
    tiers = panel_df["intended_tier"].unique()
    t_colors = {"High": "#059669", "Moderate": "#2563EB", "GrayZone": "#7C3AED", "Weak": "#EA580C", "NonBinder": "#4B5563"}
    for t in tiers:
        sub = panel_df[panel_df["intended_tier"] == t]
        ax.scatter(
            sub["mdm2_biophys_prior"],
            sub["mdmx_biophys_prior"],
            c=t_colors.get(str(t), "#000000"),
            s=82,
            edgecolors="black",
            linewidth=0.65,
            alpha=0.9,
            label=f"{t} (n={len(sub)})",
        )
    ax.plot([0.0, 1.05], [0.0, 1.05], "--", color="#6B7280", lw=1.0, label="Dual-Potency Parity Line")
    ann_offsets = {
        "PMI": (-55, 10),
        "p53_L22Y_P27S": (12, -16),
        "WT_p53_15_29": (12, -14),
        "p53_L26F": (10, -14),
        "p53_3A_mutant": (16, 28),
        "Scrambled_p53_control": (22, 4),
    }
    for _, r in panel_df[panel_df["peptide_id"].isin(list(ann_offsets.keys()))].iterrows():
        pid = str(r["peptide_id"])
        dx, dy = ann_offsets[pid]
        ax.annotate(
            pid,
            (r["mdm2_biophys_prior"], r["mdmx_biophys_prior"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.0,
            fontweight="bold",
            arrowprops={"arrowstyle": "-", "color": "#4B5563", "lw": 0.75},
        )
    ax.set_xlabel("MDM2 Biophysical Compatibility Prior")
    ax.set_ylabel("MDMX (MDM4) Compatibility Prior")
    ax.set_xlim(0.05, 1.04)
    ax.set_ylim(0.05, 1.05)
    ax.set_title("A. Dual MDM2 vs. MDMX Prioritization (24-Peptide SPR Panel)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)

    # Panel B: Developability & Formulation Map (GRAVY Hydropathy vs Net Charge pH 7.4)
    ax = axes[1]
    sc = ax.scatter(
        panel_df["gravy_hydropathy"],
        panel_df["net_charge_ph74_uncapped"],
        c=panel_df["dual_target_balance"],
        cmap="viridis",
        s=86,
        edgecolors="black",
        linewidth=0.65,
    )
    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label("Dual MDM2/MDMX Balance Score", fontsize=9.2)
    ax.axvline(0.2, color="#DC2626", linestyle="--", lw=1.05, label="Low-solubility hydrophobicity risk")
    ax.axhline(0.0, color="#6B7280", linestyle=":", lw=1.0)
    b_offsets = {
        "PMI": (8, 16),
        "pDI": (-32, 16),
        "pDI_E4W": (-66, -18),
        "WT_p53_15_29": (8, 22),
        "p53_S20K": (10, 14),
        "PMI_Y6L": (-64, 24),
    }
    for _, r in panel_df[panel_df["peptide_id"].isin(list(b_offsets.keys()))].iterrows():
        pid = str(r["peptide_id"])
        dx, dy = b_offsets[pid]
        ax.annotate(
            pid,
            (r["gravy_hydropathy"], r["net_charge_ph74_uncapped"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.0,
            fontweight="bold",
            arrowprops={"arrowstyle": "-", "color": "#4B5563", "lw": 0.75},
        )
    ax.set_xlabel("Kyte-Doolittle GRAVY Hydropathy")
    ax.set_ylabel("Net Charge at pH 7.4 (Uncapped)")
    ax.set_xlim(-1.22, 0.45)
    ax.set_ylim(-2.45, 0.24)
    ax.set_title("B. SPR Panel Formulation & Aqueous Solubility Profile")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)

    _save_both(fig, "fig3_dual_target_and_workflow")


def make_fig4() -> None:
    li_df = pd.read_csv(ANALYSIS_DIR / "li2010_spr_ala_scan_35.csv")
    sub_df = pd.read_csv(ANALYSIS_DIR / "li2010_subgroup_evaluations.csv")
    itc_df = pd.read_csv(ANALYSIS_DIR / "higbee2024_itc_thermodynamics.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.2, 11.4), constrained_layout=True)

    # Panel A: Uniform SPR Validation (Li et al., JMB 2010, 33 quantified + 2 censored)
    ax = axes[0, 0]
    grp_styles = {
        ("PMI", "WT"): ("#1D4ED8", "*", 150, "PMI WT"),
        ("PMI", "Ala_Scan"): ("#2563EB", "o", 68, "PMI Ala-Scan (n=11)"),
        ("PMI", "Truncation"): ("#06B6D4", "^", 72, "PMI Truncation (n=5)"),
        ("p53_17_28", "WT"): ("#047857", "D", 92, "p53(17-28) WT"),
        ("p53_17_28", "Ala_Scan"): ("#10B981", "s", 64, "p53 Ala-Scan (n=12)"),
        ("p53_17_28", "Truncation"): ("#EA580C", "v", 74, "p53 Truncation (n=5)"),
    }
    quant = li_df[li_df["is_measurable_both"]].copy()
    cens = li_df[~li_df["is_measurable_both"]].copy()

    for (fam, cat), (col, mkr, sz, lbl) in grp_styles.items():
        sub = quant[(quant["family"] == fam) & (quant["category"] == cat)]
        if not sub.empty:
            ax.scatter(
                sub["mdm2_biophys_prior"],
                sub["mdm2_delta_g_kcal_mol"],
                c=col,
                marker=mkr,
                s=sz,
                edgecolors="black",
                linewidth=0.65,
                alpha=0.92,
                label=lbl,
                zorder=4,
            )
    ax.scatter(
        cens["mdm2_biophys_prior"],
        cens["mdm2_delta_g_kcal_mol"],
        c="#6B7280",
        marker="X",
        s=95,
        edgecolors="black",
        linewidth=0.7,
        label="Censored KO (>375 uM; n=2)",
        zorder=5,
    )
    # Trendline over fixed-length Ala-scan + WT (n=23 quantified)
    ala_q = quant[quant["category"].isin(["WT", "Ala_Scan"])]
    coef = np.polyfit(ala_q["mdm2_biophys_prior"], ala_q["mdm2_delta_g_kcal_mol"], 1)
    xs = np.linspace(0.18, 0.96, 100)
    ax.plot(xs, np.polyval(coef, xs), "--", color="#1E293B", lw=1.3, label="Fixed-length Ala trend (rho=0.843)")

    ann_map = {
        "PMI_N8A": (-115, -6, "PMI_N8A (0.49 nM)"),
        "PMI_WT": (-106, 18, "PMI_WT (3.2 nM)"),
        "p53_P27A": (-118, 24, "p53_P27A (51 nM)"),
        "p53_17_26": (-130, -2, "p53(17-26) (75 nM)"),
        "p53_17_28_WT": (-118, -22, "p53 WT (440 nM)"),
        "PMI_3_10": (-95, -24, "PMI(3-10) (8.9 uM)"),
        "PMI_W7A": (18, 22, "PMI_W7A (160 uM)"),
        "p53_F19A": (18, -12, "F19A/W23A (>375 uM)"),
    }
    for pid, (dx, dy, txt) in ann_map.items():
        r = li_df[li_df["peptide_id"] == pid].iloc[0]
        ax.annotate(
            txt,
            (r["mdm2_biophys_prior"], r["mdm2_delta_g_kcal_mol"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.6,
            fontweight="bold",
            arrowprops={"arrowstyle": "-", "color": "#4B5563", "lw": 0.7},
            zorder=6,
        )
    ax.axhline(-9.96, color="#16A34A", linestyle=":", lw=1.05, alpha=0.85)
    ax.text(0.115, -10.12, "50 nM cutoff", fontsize=7.4, color="#15803D", fontweight="bold")
    ax.set_xlabel("Biophysical Compatibility Prior (mdm2_biophys_prior)")
    ax.set_ylabel("Experimental MDM2 dG_bind (kcal/mol)")
    ax.set_xlim(0.08, 1.03)
    ax.set_ylim(-13.6, -3.5)
    ax.invert_yaxis()  # Stronger binding (-12.7 kcal/mol) upward!
    ax.set_title("A. Li et al. (2010) Uniform Competition SPR (n=33 Quant + 2 KO)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.2, ncol=2)

    # Panel B: Subgroup Forest Plot (Spearman rho +/- 95% Bootstrap CI)
    ax = axes[0, 1]
    order_keys = [
        ("li2010_ala_scan_23_quant_mdm2", "Fixed-Length Ala Scan (n=23)", "#059669"),
        ("li2010_ala_scan_25_censored_mdm2", "Ala Scan + Censored KO (n=25)", "#047857"),
        ("li2010_all35_censored_mdm2_biophys_prior", "All Peptides + Censored KO (n=35)", "#2563EB"),
        ("li2010_quant33_mdm2_biophys_prior_le50nm", "All Quantified MDM2 (n=33)", "#1D4ED8"),
        ("li2010_quant33_mdmx_biophys_prior_le50nm", "All Quantified MDMX (n=33)", "#7C3AED"),
        ("li2010_pmi_17_mdm2", "PMI Scaffold Family (n=17)", "#0284C7"),
        ("li2010_p53_18_censored_mdm2", "p53 Family + Censored (n=18)", "#0D9488"),
        ("li2010_p53_16_quant_mdm2", "p53 Family Quantified (n=16)", "#D97706"),
        ("li2010_truncations_12_with_wt_mdm2", "Truncations + WT Only (n=12)", "#DC2626"),
        ("li2010_quant33_mdm2_helix_score", "Helix Propensity Alone (n=33)", "#6B7280"),
    ]
    sub_idx = sub_df.set_index("metric_name")
    y_pos = np.arange(len(order_keys))[::-1]
    for pos, (key, lbl, col) in zip(y_pos, order_keys):
        row = sub_idx.loc[key]
        rho = float(row["spearman_rho"])
        lo = float(row["spearman_ci95_low"])
        hi = float(row["spearman_ci95_high"])
        auc = row["roc_auc_strong_binder"]
        ax.errorbar(
            rho,
            pos,
            xerr=[[max(0.0, rho - lo)], [max(0.0, hi - rho)]],
            fmt="o",
            color=col,
            ecolor=col,
            elinewidth=2.0,
            capsize=4.5,
            markersize=7.5,
        )
        auc_txt = f"AUC={float(auc):.2f}" if pd.notna(auc) else ""
        ax.text(max(hi + 0.03, rho + 0.04), pos, f"{rho:.3f} {auc_txt}", va="center", ha="left", fontsize=7.8, fontweight="bold")
    ax.axvline(0.0, color="#374151", linestyle="-", lw=0.9)
    ax.axvline(0.60, color="#16A34A", linestyle="--", lw=0.9, alpha=0.75, label="Target benchmark (rho=0.60)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([k[1] for k in order_keys])
    ax.set_xlim(-0.42, 1.24)
    ax.set_xlabel("Spearman Rank Correlation rho (95% Bootstrap CI)")
    ax.set_title("B. Subgroup Generalization & Truncation Boundary")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.8)

    # Panel C: Cross-Paralog MDM2 vs MDMX Experimental pKd (n=33)
    ax = axes[1, 0]
    for (fam, cat), (col, mkr, sz, lbl) in grp_styles.items():
        sub = quant[(quant["family"] == fam) & (quant["category"] == cat)]
        if not sub.empty:
            ax.scatter(
                sub["mdm2_pkd"],
                sub["mdmx_pkd"],
                c=col,
                marker=mkr,
                s=sz,
                edgecolors="black",
                linewidth=0.65,
                alpha=0.92,
                label=lbl,
            )
    ax.plot([3.5, 9.6], [3.5, 9.6], "--", color="#4B5563", lw=1.0, label="Equipotency line (MDM2 = MDMX)")
    c_ann = {
        "PMI_N8A": (-36, -42, "PMI_N8A\n(0.49 vs 2.4 nM)"),
        "PMI_WT": (-115, 22, "PMI_WT\n(3.2 vs 8.5 nM)"),
        "p53_P27A": (16, -24, "p53_P27A\n(51 vs 240 nM)"),
        "PMI_L10A": (-110, 26, "PMI_L10A Inversion\n(890 vs 430 nM)"),
        "PMI_W7A": (-10, 32, "PMI_W7A"),
    }
    for pid, (dx, dy, txt) in c_ann.items():
        r = quant[quant["peptide_id"] == pid].iloc[0]
        ax.annotate(
            txt,
            (r["mdm2_pkd"], r["mdmx_pkd"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.6,
            fontweight="bold",
            arrowprops={"arrowstyle": "-", "color": "#4B5563", "lw": 0.7},
        )
    ax.text(
        0.04,
        0.92,
        "Across n=33 quantified:\nSpearman rho = 0.978 (p=8.9e-23)\nPearson r(pKd) = 0.987 (p=5.1e-26)",
        transform=ax.transAxes,
        fontsize=8.2,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1"},
    )
    ax.set_xlabel("Experimental MDM2 Affinity (pKd = -log10 Kd[M])")
    ax.set_ylabel("Experimental MDMX Affinity (pKd = -log10 Kd[M])")
    ax.set_xlim(3.5, 9.65)
    ax.set_ylim(3.3, 9.3)
    ax.set_title("C. Dual-Paralog Conservation & Selectivity Inversion")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.5)

    # Panel D: Higbee et al. (2024) Construct Boundary & P27A Entropic Relief (ITC)
    ax = axes[1, 1]
    conds = [
        ("16-29", "MDM2(17-125)", "p53(16-29)\nMDM2(17-125)"),
        ("16-29", "MDMX(23-111)", "p53(16-29)\nMDMX(23-111)"),
        ("17-35", "MDM2(17-125)", "p53(17-35)\nMDM2(17-125)"),
        ("17-35", "MDM2(25-109)", "p53(17-35)\nMDM2(25-109)"),
        ("17-35", "MDMX(23-111)", "p53(17-35)\nMDMX(23-111)"),
    ]
    wt_pkd = []
    p27a_pkd = []
    fold_gains = []
    xlabels = []
    for span, rcon, xlbl in conds:
        sub_c = itc_df[(itc_df["peptide_span"] == span) & (itc_df["receptor_construct"] == rcon)]
        k_wt = float(sub_c[sub_c["variant"] == "WT"]["kd_nm"].iloc[0])
        k_mut = float(sub_c[sub_c["variant"] == "P27A"]["kd_nm"].iloc[0])
        wt_pkd.append(-np.log10(k_wt * 1e-9))
        p27a_pkd.append(-np.log10(k_mut * 1e-9))
        fold_gains.append(k_wt / k_mut)
        xlabels.append(xlbl)
    x = np.arange(len(conds))
    w = 0.36
    b1 = ax.bar(x - w / 2, wt_pkd, width=w, color="#64748B", edgecolor="black", lw=0.6, label="WT p53 ITC pKd")
    b2 = ax.bar(x + w / 2, p27a_pkd, width=w, color="#059669", edgecolor="black", lw=0.6, label="P27A Helix-Stabilized ITC pKd")
    for idx_b, fg in enumerate(fold_gains):
        top = max(wt_pkd[idx_b], p27a_pkd[idx_b])
        ax.text(x[idx_b] + w / 2, p27a_pkd[idx_b] + 0.08, f"{fg:.1f}x\ntighter", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#065F46")
    ax.text(
        0.03,
        0.87,
        "ITC Conformational Entropy Relief (16-29):\n"
        "MDM2(17-125): -TdS +6.41 -> +3.62 (-2.79 kcal/mol)\n"
        "MDMX(23-111): -TdS relief = -2.53 kcal/mol",
        transform=ax.transAxes,
        fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#ECFDF5", "edgecolor": "#6EE7B7"},
    )
    ax.set_xticks(x)
    ax.set_xticklabels(xlabels)
    ax.set_ylim(5.5, 9.75)
    ax.set_ylabel("Experimental ITC Affinity (pKd)")
    ax.set_title("D. Higbee et al. (2024) Construct Boundary & P27A Entropic Relief")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=8.0)

    _save_both(fig, "fig4_literature_spr_itc_validation")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print(f"Generated 4 PNG+PDF figure pairs in {FIG_DIR}")


if __name__ == "__main__":
    main()
