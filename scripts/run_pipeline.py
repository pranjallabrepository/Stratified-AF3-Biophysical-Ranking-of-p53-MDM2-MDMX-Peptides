#!/usr/bin/env python3
"""End-to-end reproducible computational workflow for p53-MDM2/MDMX peptide ranking."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import yaml

from p53_mdm2_af3.af3_io import (
    build_alphafold3_local_job,
    export_alphafoldserver_batches,
    load_af3_samples_from_zip,
)
from p53_mdm2_af3.biophysics import summarize_benchmarks_biophysics
from p53_mdm2_af3.interface_scoring import (
    aggregate_sample_scores,
    generate_calibrated_synthetic_af3_sample,
    score_af3_sample,
)
from p53_mdm2_af3.literature_benchmarks import (
    HIGBEE2024_ITC_DATASET,
    LI2010_UNIFORM_SPR_DATASET,
    evaluate_li2010_spr_benchmarks,
    score_li2010_dataset,
)
from p53_mdm2_af3.sequences import (
    BENCHMARK_PEPTIDES,
    RECEPTOR_CONSTRUCTS,
    TP53_P04637,
    get_receptor_construct,
)
from p53_mdm2_af3.spr_evaluation import (
    evaluate_ranking_against_spr,
    kd_nm_to_delta_g,
    select_stratified_spr_panel,
    simulate_selection_bias_and_power,
)
from p53_mdm2_af3.variant_designer import build_curated_library

ROOT = Path(__file__).resolve().parent.parent


def _write_synthetic_zip_fixture(zip_path: Path, construct_id: str, pep_id: str, pep_seq: str, quality: float, iptm_hint: float | None) -> None:
    """Create a realistic AF3 Server format ZIP archive containing 5 diffusion samples (`is_synthetic` test fixture)."""
    import zipfile

    rec = get_receptor_construct(construct_id)
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for idx in range(5):
            sample = generate_calibrated_synthetic_af3_sample(
                job_name=f"{construct_id}__{pep_id}",
                sample_id=f"model_{idx}",
                receptor_seq=rec.sequence,
                peptide_seq=pep_seq,
                receptor_pocket_residues=rec.pocket_residues_local_1base,
                quality_level=quality,
                reported_iptm=(iptm_hint if iptm_hint is not None else None),
                seed=100 + idx,
            )
            stem = f"fold_{construct_id.lower()}__{pep_id.lower()}"
            zf.writestr(f"{stem}_summary_confidences_{idx}.json", json.dumps(sample.summary, indent=2))
            full_payload = {
                "pae": sample.pae.tolist(),
                "token_chain_ids": sample.token_chain_ids,
                "atom_plddts": sample.atom_plddts.tolist() if sample.atom_plddts is not None else [],
                "atom_chain_ids": sample.atom_chain_ids or [],
            }
            zf.writestr(f"{stem}_full_data_{idx}.json", json.dumps(full_payload))
            cif_lines = [
                f"data_{stem}_model_{idx}",
                "#",
                "loop_",
                "_atom_site.group_PDB",
                "_atom_site.id",
                "_atom_site.type_symbol",
                "_atom_site.label_atom_id",
                "_atom_site.label_comp_id",
                "_atom_site.label_asym_id",
                "_atom_site.label_seq_id",
                "_atom_site.Cartn_x",
                "_atom_site.Cartn_y",
                "_atom_site.Cartn_z",
                "_atom_site.B_iso_or_equiv",
            ]
            for a_i, atom in enumerate(sample.atoms, start=1):
                cif_lines.append(
                    f"ATOM {a_i} {atom.element} {atom.atom_name} {atom.res_name} "
                    f"{atom.chain_id} {atom.res_id} {atom.x:.3f} {atom.y:.3f} {atom.z:.3f} {atom.plddt:.2f}"
                )
            zf.writestr(f"{stem}_model_{idx}.cif", "\n".join(cif_lines) + "\n")


def main() -> None:
    cfg = yaml.safe_load((ROOT / "configs" / "default.yaml").read_text(encoding="utf-8"))
    results_dir = ROOT / "results"
    lib_dir = results_dir / "library"
    af3_dir = results_dir / "af3_server_batches"
    analysis_dir = results_dir / "analysis"
    reports_dir = results_dir / "reports"
    synth_zip_dir = analysis_dir / "synthetic_af3_fixtures"
    for d in (lib_dir, af3_dir, analysis_dir, reports_dir, synth_zip_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. Design full peptide variant library & calculate biophysical descriptors
    variants = build_curated_library(
        include_combinatorial=True,
        n_combinatorial=12,
        seed=int(cfg["project"]["random_seed"]),
    )
    lib_df = pd.DataFrame([v.to_dict() for v in variants])
    lib_df.to_csv(lib_dir / "p53_peptide_library.csv", index=False)

    # Select stratified 24-peptide wet-lab SPR validation panel (zero top-k range restriction)
    panel_rows = select_stratified_spr_panel(
        lib_df.to_dict(orient="records"),
        quotas=cfg["spr_validation"]["stratum_quotas"],
        rank_key="mdm2_biophys_prior",
    )
    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(lib_dir / "stratified_spr_panel_24.csv", index=False)

    # 2. Export AlphaFold Server JSON batches (pilot + full dual-target MDM2/MDMX panels)
    pilot_ids = ["PMI", "pDI", "pDIQ", "WT_p53_15_29", "WT_p53_17_28", "p53_P27A", "p53_L22Y_P27A", "p53_3A_mutant", "Scrambled_p53_control", "PMI_3A_mutant"]
    pilot_peps = [(v.peptide_id, v.sequence) for v in variants if v.peptide_id in pilot_ids]
    pilot_receptors = [get_receptor_construct(cid) for cid in cfg["receptors"]["primary"]]
    export_alphafoldserver_batches(
        receptors=pilot_receptors,
        peptides=pilot_peps,
        out_dir=af3_dir,
        prefix="pilot_3receptors_10peptides",
        jobs_per_file=30,
        model_seeds=cfg["alphafold_server"]["pilot_seeds"],
        use_structure_template=True,
    )

    # Full stratified 24-peptide panel paired against MDM2_core_17_125 and MDMX_core_15_129
    spr_peps = [(str(r["peptide_id"]), str(r["sequence"])) for r in panel_rows]
    export_alphafoldserver_batches(
        receptors=[get_receptor_construct("MDM2_core_17_125"), get_receptor_construct("MDMX_core_15_129")],
        peptides=spr_peps,
        out_dir=af3_dir,
        prefix="spr_panel_24_mdm2_mdmx",
        jobs_per_file=30,
        model_seeds=cfg["alphafold_server"]["pilot_seeds"],
        use_structure_template=True,
    )

    # Full 35-peptide Li et al. (2010) uniform SPR validation batch paired against exact MDM2(25-109) & MDMX(15-129)
    li_peps = [(e.peptide_id, e.sequence) for e in LI2010_UNIFORM_SPR_DATASET]
    export_alphafoldserver_batches(
        receptors=[get_receptor_construct("MDM2_core_25_109"), get_receptor_construct("MDMX_core_15_129")],
        peptides=li_peps,
        out_dir=af3_dir,
        prefix="li2010_spr35_benchmark",
        jobs_per_file=30,
        model_seeds=cfg["alphafold_server"]["pilot_seeds"],
        use_structure_template=True,
    )

    # Export construct-length dilution diagnostic JSONs for local AF3 (v4 dialect)
    diag_dir = af3_dir / "local_af3_construct_diagnostics"
    diag_dir.mkdir(parents=True, exist_ok=True)
    for cname, rseq in [
        ("MDM2_core_17_125_plus_p53_15_29", get_receptor_construct("MDM2_core_17_125").sequence),
        ("MDM2_full_plus_p53_15_29", get_receptor_construct("MDM2_full").sequence),
        ("MDM2_core_17_125_plus_p53_full393", get_receptor_construct("MDM2_core_17_125").sequence),
    ]:
        pseq = TP53_P04637 if "full393" in cname else BENCHMARK_PEPTIDES["WT_p53_15_29"].sequence
        job = build_alphafold3_local_job(cname, rseq, pseq)
        (diag_dir / f"{cname}.json").write_text(json.dumps(job, indent=2) + "\n", encoding="utf-8")

    # 3. Literature benchmark table (authentic published Kd + Slide 9 AF3 ipTM vs sequence biophysics)
    lit_rows = summarize_benchmarks_biophysics()
    for row in lit_rows:
        row["mdm2_delta_g_kcal_mol"] = (
            round(kd_nm_to_delta_g(float(row["mdm2_kd_nm"])), 3) if row["mdm2_kd_nm"] is not None else None
        )
        row["mdmx_delta_g_kcal_mol"] = (
            round(kd_nm_to_delta_g(float(row["mdmx_kd_nm"])), 3) if row["mdmx_kd_nm"] is not None else None
        )
    lit_df = pd.DataFrame(lit_rows)
    lit_df.to_csv(analysis_dir / "literature_benchmark_biophysics.csv", index=False)

    # Quantitative literature rank correlation check on MDM2 and MDMX Kd values (N=5 quantitative benchmarks)
    quant_lit = lit_df.dropna(subset=["mdm2_kd_nm"])
    lit_corr_mdm2 = evaluate_ranking_against_spr(
        quant_lit["mdm2_biophys_prior"].tolist(),
        quant_lit["mdm2_kd_nm"].tolist(),
        metric_name="BioPrior_vs_Literature_MDM2_Kd",
        n_bootstrap=1000,
        n_permutations=1000,
    )

    # 4. Synthetic AF3 ZIP archive round-trip & PAE/mmCIF interface scoring demonstration (transparently tagged synthetic)
    rec_mdm2 = get_receptor_construct("MDM2_core_17_125")
    synth_specs = [
        ("PMI", 0.90, 0.844),
        ("pDI", 0.88, None),
        ("p53_L22Y_P27A", 0.86, None),
        ("WT_p53_15_29", 0.74, 0.746),
        ("p53_F19Y", 0.62, None),
        ("p53_W23A", 0.36, None),
        ("Scrambled_p53_control", 0.22, 0.352),
        ("p53_3A_mutant", 0.20, 0.348),
    ]
    v_map = {v.peptide_id: v.sequence for v in variants}
    synth_records = []
    for pid, qual, iptm_hint in synth_specs:
        zpath = synth_zip_dir / f"synthetic_{rec_mdm2.construct_id}__{pid}.zip"
        _write_synthetic_zip_fixture(zpath, rec_mdm2.construct_id, pid, v_map[pid], qual, iptm_hint)
        parsed = load_af3_samples_from_zip(zpath)
        for smp in parsed:
            synth_records.append(
                score_af3_sample(
                    smp,
                    receptor_chain="A",
                    peptide_chain="B",
                    receptor_pocket_residues=rec_mdm2.pocket_residues_local_1base,
                    is_synthetic=True,
                )
            )
    synth_agg = aggregate_sample_scores(synth_records)
    pd.DataFrame(synth_agg).to_csv(analysis_dir / "synthetic_af3_interface_benchmark.csv", index=False)

    # 5. Range-restriction / Selection-bias Monte Carlo simulation (primary N=10..32 + 45-condition sensitivity grid)
    bias_rows = simulate_selection_bias_and_power(
        true_pop_rho=0.72,
        sample_sizes=(10, 15, 20, 24, 32),
        top_fraction_truncation=0.30,
        n_mc=int(cfg["spr_validation"]["n_permutations"]),
        seed=int(cfg["project"]["random_seed"]),
    )
    bias_df = pd.DataFrame(bias_rows)
    bias_df.to_csv(analysis_dir / "spr_selection_bias_simulation.csv", index=False)

    grid_rows: list[dict[str, object]] = []
    for r_true in (0.55, 0.72, 0.85):
        for cutoff in (0.20, 0.30, 0.50):
            sub_rows = simulate_selection_bias_and_power(
                true_pop_rho=r_true,
                sample_sizes=(10, 15, 20, 24, 32),
                top_fraction_truncation=cutoff,
                n_mc=800,
                seed=int(cfg["project"]["random_seed"]),
            )
            for sr in sub_rows:
                sr["top_fraction_truncation"] = cutoff
                grid_rows.append(sr)
    grid_df = pd.DataFrame(grid_rows)
    grid_df.to_csv(analysis_dir / "spr_selection_bias_sensitivity_grid.csv", index=False)

    # 6. Peer-reviewed 35-peptide uniform SPR dataset (Li et al., JMB 2010) & ITC (Higbee et al., JMB 2024)
    li_df = pd.DataFrame(score_li2010_dataset())
    li_df.to_csv(analysis_dir / "li2010_spr_ala_scan_35.csv", index=False)

    li_eval = evaluate_li2010_spr_benchmarks(
        n_bootstrap=int(cfg["spr_validation"]["n_bootstrap"]),
        n_permutations=int(cfg["spr_validation"]["n_permutations"]),
        seed=int(cfg["project"]["random_seed"]),
    )
    li_eval_df = pd.DataFrame(list(li_eval["evaluations"].values()))
    li_eval_df.to_csv(analysis_dir / "li2010_subgroup_evaluations.csv", index=False)

    higbee_df = pd.DataFrame([h.to_dict() for h in HIGBEE2024_ITC_DATASET])
    higbee_df.to_csv(analysis_dir / "higbee2024_itc_thermodynamics.csv", index=False)

    # 7. Export machine-readable Supplementary Tables under manuscript/supplementary_tables/
    supp_dir = ROOT / "manuscript" / "supplementary_tables"
    supp_dir.mkdir(parents=True, exist_ok=True)
    rec_rows = [
        {
            "construct_id": rc.construct_id,
            "gene": rc.gene,
            "uniprot_id": rc.uniprot_id,
            "span": f"{rc.start_res}-{rc.end_res}",
            "length_aa": len(rc.sequence),
            "includes_lid": rc.includes_lid,
            "pocket_indices_local_1base": ",".join(map(str, rc.pocket_residues_local_1base)),
            "description": rc.description,
            "sequence": rc.sequence,
        }
        for rc in RECEPTOR_CONSTRUCTS.values()
    ]
    pd.DataFrame(rec_rows).to_csv(supp_dir / "Table_S1_receptor_constructs.csv", index=False)
    lib_df.to_csv(supp_dir / "Table_S2_curated_variant_library.csv", index=False)
    panel_df.to_csv(supp_dir / "Table_S3_stratified_spr_panel_24.csv", index=False)
    li_df.to_csv(supp_dir / "Table_S4_li2010_uniform_spr_35_peptides.csv", index=False)
    li_eval_df.to_csv(supp_dir / "Table_S5_li2010_subgroup_validation.csv", index=False)
    higbee_df.to_csv(supp_dir / "Table_S6_higbee2024_itc_thermodynamics.csv", index=False)
    grid_df.to_csv(supp_dir / "Table_S7_selection_bias_sensitivity_grid.csv", index=False)
    pd.DataFrame(synth_agg).to_csv(supp_dir / "Table_S8_synthetic_af3_zip_calibration.csv", index=False)

    # 8. Summary JSON & Markdown report
    summary_payload = {
        "library_total_variants": len(lib_df),
        "stratum_counts": lib_df["stratum"].value_counts().to_dict(),
        "stratified_spr_panel_size": len(panel_df),
        "af3_server_batches_exported": len(list(af3_dir.glob("*.json"))),
        "slide9_pilot_iptm_reported": {
            "PMI": 0.844,
            "WT_p53_15_29": 0.746,
            "Scrambled": 0.352,
            "3A_mutant": 0.348,
        },
        "literature_biophys_validation_n5": lit_corr_mdm2.to_dict(),
        "li2010_uniform_spr_validation": li_eval,
        "selection_bias_n24_row": bias_df[bias_df["n_candidates"] == 24].to_dict(orient="records")[0],
        "synthetic_fixture_job_count": len(synth_agg),
    }
    (reports_dir / "pipeline_summary.json").write_text(json.dumps(summary_payload, indent=2) + "\n", encoding="utf-8")

    q33 = li_eval["evaluations"]["li2010_quant33_mdm2_biophys_prior_le50nm"]
    ala23 = li_eval["evaluations"]["li2010_ala_scan_23_quant_mdm2"]
    md_report = [
        "# Pipeline Run Summary Report",
        "",
        f"- **Designed Library Size:** {len(lib_df)} unique canonical p53/PMI/pDI variants",
        f"- **Stratified SPR Panel Selected:** {len(panel_df)} peptides across High/Moderate/GrayZone/Negative strata",
        f"- **AlphaFold Server JSON Batches Exported:** {len(list(af3_dir.glob('*.json')))} files in `results/af3_server_batches/`",
        f"- **Literature Benchmark (`N=5`) BioPrior vs MDM2 Kd:** Spearman `rho = {lit_corr_mdm2.spearman_rho}` (permutation `p = {lit_corr_mdm2.permutation_p_value}`)",
        f"- **Li et al. (2010) Uniform SPR Quantified (`N=33`) BioPrior vs MDM2 Kd:** Spearman `rho = {q33['spearman_rho']}` (`95% CI [{q33['spearman_ci95_low']}, {q33['spearman_ci95_high']}]`, `p = {q33['spearman_p_value']}`, ROC-AUC `= {q33['roc_auc_strong_binder']}`)",
        f"- **Li et al. (2010) Fixed-Length Ala Scan (`N=23`):** Spearman `rho = {ala23['spearman_rho']}`, ROC-AUC `= {ala23['roc_auc_strong_binder']}`",
        "- **Selection-Bias Simulation (`true rho = 0.72`, `N = 24`):** "
        f"Stratified `rho = {summary_payload['selection_bias_n24_row']['stratified_mean_rho']}` (power `{summary_payload['selection_bias_n24_row']['stratified_power_alpha05']}`) "
        f"vs. Top-30% truncated `rho = {summary_payload['selection_bias_n24_row']['top_restricted_mean_rho']}` (power `{summary_payload['selection_bias_n24_row']['top_restricted_power_alpha05']}`).",
        "",
        "> Synthetic AF3 fixture ZIPs in `results/analysis/synthetic_af3_fixtures/` validate the full ZIP + PAE + mmCIF scoring pipeline; replace or augment with real AF3 Server ZIP downloads via `p53-mdm2-pipeline score-af3`.",
    ]
    (reports_dir / "pipeline_report.md").write_text("\n".join(md_report) + "\n", encoding="utf-8")
    print("Pipeline run completed successfully.")


if __name__ == "__main__":
    main()
