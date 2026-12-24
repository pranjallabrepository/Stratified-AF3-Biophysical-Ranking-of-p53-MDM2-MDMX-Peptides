"""Unit and integration tests for AF3 Server JSON export, mmCIF parser, ZIP ingestion, ipSAE, pDockQ2, and LIS."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path

import numpy as np

from p53_mdm2_af3.af3_io import (
    build_alphafold3_local_job,
    build_alphafoldserver_job,
    export_alphafoldserver_batches,
    load_af3_samples_from_zip,
    parse_mmcif_atoms,
    validate_alphafoldserver_batch,
)
from p53_mdm2_af3.interface_scoring import (
    compute_ipsae,
    compute_lis,
    compute_pdockq2,
    generate_calibrated_synthetic_af3_sample,
    score_af3_sample,
)
from p53_mdm2_af3.sequences import get_receptor_construct


def test_alphafoldserver_batch_export_chunking_and_schema(tmp_path: Path) -> None:
    rec = get_receptor_construct("MDM2_core_17_125")
    peps = [(f"pep_{i}", "TSFAEYWNLLSP") for i in range(35)]
    files = export_alphafoldserver_batches(
        receptors=[rec],
        peptides=peps,
        out_dir=tmp_path,
        jobs_per_file=30,
        model_seeds=[11, 22],
    )
    batch_files = sorted(p for p in files if p.name.endswith(".json") and "manifest" not in p.name)
    assert len(batch_files) == 2
    b1 = json.loads(batch_files[0].read_text(encoding="utf-8"))
    b2 = json.loads(batch_files[1].read_text(encoding="utf-8"))
    assert len(b1) == 30 and len(b2) == 5
    validate_alphafoldserver_batch(b1)
    validate_alphafoldserver_batch(b2)
    assert b1[0]["dialect"] == "alphafoldserver"
    assert b1[0]["version"] == 1
    assert "maxTemplateDate" not in b1[0]["sequences"][0]["proteinChain"]


def test_local_af3_json_builder() -> None:
    j = build_alphafold3_local_job("test_job", "SQIPASEQ", "SQETFSDLWKLLPEN", model_seeds=[1, 2, 3])
    assert j["dialect"] == "alphafold3" and j["version"] == 4
    assert j["sequences"][0]["protein"]["id"] == "A"
    assert j["sequences"][1]["protein"]["id"] == "B"


def test_exact_ipsae_lis_pdockq2_math_and_zip_roundtrip(tmp_path: Path) -> None:
    rec = get_receptor_construct("MDM2_core_17_125")
    strong = generate_calibrated_synthetic_af3_sample(
        "MDM2__PMI", "model_0", rec.sequence, "TSFAEYWNLLSP", rec.pocket_residues_local_1base, quality_level=0.92, reported_iptm=0.844, seed=1
    )
    weak = generate_calibrated_synthetic_af3_sample(
        "MDM2__3A", "model_0", rec.sequence, "SQETASDLAKLAPEN", rec.pocket_residues_local_1base, quality_level=0.18, reported_iptm=0.348, seed=2
    )
    s_strong = score_af3_sample(strong, receptor_pocket_residues=rec.pocket_residues_local_1base, is_synthetic=True)
    s_weak = score_af3_sample(weak, receptor_pocket_residues=rec.pocket_residues_local_1base, is_synthetic=True)

    assert s_strong.ipsae_min > 0.50
    assert s_strong.ipsae2_min > 0.75
    assert s_strong.pdockq2_min > 0.23
    assert s_strong.lis > 0.50
    assert s_strong.pocket_engagement_fraction >= 0.60
    assert s_weak.ipsae_min == 0.0
    assert s_weak.pdockq2_min == 0.0
    assert s_weak.lis == 0.0
    assert s_weak.pocket_engagement_fraction == 0.0

    # Verify ZIP archive ingestion (both AlphaFold Server naming & mmCIF parsing)
    zpath = tmp_path / "server_download.zip"
    cif_text = "\n".join(
        [
            "data_test",
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.label_atom_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_seq_id",
            "_atom_site.type_symbol",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.B_iso_or_equiv",
        ]
        + [
            f"ATOM {a.atom_name} {a.res_name} {a.chain_id} {a.res_id} {a.element} {a.x:.3f} {a.y:.3f} {a.z:.3f} {a.plddt:.2f}"
            for a in strong.atoms
        ]
    )
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.writestr("fold_mdm2_pmi_summary_confidences_0.json", json.dumps(strong.summary))
        zf.writestr(
            "fold_mdm2_pmi_full_data_0.json",
            json.dumps({"pae": strong.pae.tolist(), "token_chain_ids": strong.token_chain_ids}),
        )
        zf.writestr("fold_mdm2_pmi_model_0.cif", cif_text)

    loaded = load_af3_samples_from_zip(zpath)
    assert len(loaded) == 1
    assert loaded[0].job_name == "mdm2_pmi"
    assert len(parse_mmcif_atoms(cif_text)) == len(strong.atoms)

    # Known analytical PAE corner check
    pae = np.full((6, 6), 25.0)
    pae[0:3, 3:6] = 2.0
    pae[3:6, 0:3] = 2.0
    toks = ["A", "A", "A", "B", "B", "B"]
    ip = compute_ipsae(pae, toks)
    li = compute_lis(pae, toks)
    # n_i=3 -> d0(3)=1.0, (1/(1+2^2)) = 0.2 for ipSAE (d0min=1.0), and for ipSAE2 (d0min=2.0): 1/(1+1^2)=0.5
    assert abs(ip["ipsae_min"] - 0.2) < 1e-4
    assert abs(ip["ipsae2_min"] - 0.5) < 1e-4
    assert abs(li["lis"] - (10.0 / 12.0)) < 1e-4
