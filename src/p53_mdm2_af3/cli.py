"""Unified command-line interface for p53–MDM2/MDMX AlphaFold 3 ranking & SPR validation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from .af3_io import export_alphafoldserver_batches, load_af3_samples_from_directory
from .interface_scoring import aggregate_sample_scores, score_af3_sample
from .sequences import get_receptor_construct
from .spr_evaluation import evaluate_ranking_against_spr, simulate_selection_bias_and_power
from .variant_designer import build_curated_library


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="p53-mdm2-pipeline",
        description="p53–MDM2/MDMX AlphaFold 3 variant design, PAE/mmCIF scoring, and SPR validation CLI",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_lib = sub.add_parser("design-library", help="Generate stratified p53/PMI/pDI peptide library CSV")
    p_lib.add_argument("--out", type=Path, required=True)
    p_lib.add_argument("--n-comb", type=int, default=12)
    p_lib.add_argument("--seed", type=int, default=42)

    p_exp = sub.add_parser("export-af3", help="Export chunked AlphaFold Server JSON batches")
    p_exp.add_argument("--receptors", nargs="+", default=["MDM2_core_17_125", "MDM2_lid_1_125", "MDMX_core_15_129"])
    p_exp.add_argument("--out-dir", type=Path, required=True)
    p_exp.add_argument("--seeds", nargs="+", type=int, default=[101, 202, 303, 404, 505])

    p_score = sub.add_parser("score-af3", help="Score real AlphaFold Server / AF3 ZIP or directory outputs")
    p_score.add_argument("--input-dir", type=Path, required=True)
    p_score.add_argument("--out", type=Path, required=True)

    p_spr = sub.add_parser("evaluate-spr", help="Compute Spearman rank correlation & bootstrap CI vs SPR Kd CSV")
    p_spr.add_argument("--scores", type=Path, required=True)
    p_spr.add_argument("--spr", type=Path, required=True)
    p_spr.add_argument("--score-col", type=str, default="ipsae_min_mean")
    p_spr.add_argument("--kd-col", type=str, default="kd_nm")
    p_spr.add_argument("--out", type=Path, required=True)

    p_sim = sub.add_parser("simulate-bias", help="Run stratified vs top-restricted SPR selection-bias simulation")
    p_sim.add_argument("--out", type=Path, required=True)
    p_sim.add_argument("--true-rho", type=float, default=0.72)

    args = parser.parse_args(argv)

    if args.command == "design-library":
        variants = build_curated_library(n_combinatorial=args.n_comb, seed=args.seed)
        df = pd.DataFrame([v.to_dict() for v in variants])
        args.out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(args.out, index=False)
        print(f"Wrote {len(df)} unique peptide variants to {args.out}")
        return 0

    if args.command == "export-af3":
        variants = build_curated_library()
        receptors = [get_receptor_construct(cid) for cid in args.receptors]
        files = export_alphafoldserver_batches(
            receptors=receptors,
            peptides=[(v.peptide_id, v.sequence) for v in variants],
            out_dir=args.out_dir,
            model_seeds=args.seeds,
        )
        print(f"Exported {len(files)} AlphaFold Server batch/manifest files into {args.out_dir}")
        return 0

    if args.command == "score-af3":
        samples = load_af3_samples_from_directory(args.input_dir)
        if not samples:
            raise SystemExit(f"No AF3 summary_confidences + PAE files found in {args.input_dir}")
        records = [score_af3_sample(s) for s in samples]
        agg = aggregate_sample_scores(records)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(agg).to_csv(args.out, index=False)
        print(f"Scored {len(records)} models across {len(agg)} jobs -> {args.out}")
        return 0

    if args.command == "evaluate-spr":
        scores_df = pd.read_csv(args.scores)
        spr_df = pd.read_csv(args.spr)
        merged = scores_df.merge(spr_df, on="job_name", how="inner")
        res = evaluate_ranking_against_spr(
            merged[args.score_col].tolist(),
            merged[args.kd_col].tolist(),
            metric_name=args.score_col,
        )
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(res.to_dict(), indent=2) + "\n", encoding="utf-8")
        print(json.dumps(res.to_dict(), indent=2))
        return 0

    if args.command == "simulate-bias":
        rows = simulate_selection_bias_and_power(true_pop_rho=args.true_rho)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(args.out, index=False)
        print(f"Saved selection-bias simulation table to {args.out}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
