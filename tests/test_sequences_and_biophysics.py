"""Unit tests for canonical UniProt sequences, receptor constructs, variant library, and sequence biophysics."""

from __future__ import annotations

import pytest

from p53_mdm2_af3.biophysics import compute_helix_propensity, detect_best_triad, score_peptide_biophysics
from p53_mdm2_af3.sequences import (
    BENCHMARK_PEPTIDES,
    MDM2_Q00987,
    MDMX_O15151,
    TP53_P04637,
    get_receptor_construct,
    validate_canonical_sequence,
)
from p53_mdm2_af3.variant_designer import build_curated_library


def test_canonical_uniprot_sequences_and_slices() -> None:
    assert len(TP53_P04637) == 393
    assert len(MDM2_Q00987) == 491
    assert len(MDMX_O15151) == 490
    assert TP53_P04637[14:29] == "SQETFSDLWKLLPEN"
    mdm2_core = get_receptor_construct("MDM2_core_17_125")
    assert len(mdm2_core.sequence) == 109
    assert not mdm2_core.includes_lid
    assert len(mdm2_core.pocket_residues_local_1base) == 14
    mdmx_core = get_receptor_construct("MDMX_core_15_129")
    assert len(mdmx_core.sequence) == 115
    assert len(mdmx_core.pocket_residues_local_1base) == 14


def test_invalid_noncanonical_residues_raise() -> None:
    with pytest.raises(ValueError, match="non-canonical"):
        validate_canonical_sequence("SQETFSDLWKXLPEN")


def test_biophysics_discriminates_active_triads_from_controls() -> None:
    pmi = score_peptide_biophysics(BENCHMARK_PEPTIDES["PMI"].sequence)
    wt = score_peptide_biophysics(BENCHMARK_PEPTIDES["WT_p53_15_29"].sequence)
    p3a = score_peptide_biophysics(BENCHMARK_PEPTIDES["p53_3A_mutant"].sequence)
    scr = score_peptide_biophysics(BENCHMARK_PEPTIDES["Scrambled_p53_control"].sequence)

    assert pmi.has_canonical_triad
    assert wt.has_canonical_triad
    assert not p3a.has_canonical_triad
    assert not scr.has_canonical_triad
    assert pmi.mdm2_biophys_prior > wt.mdm2_biophys_prior > 0.60
    assert p3a.mdm2_biophys_prior < 0.25
    assert scr.mdm2_biophys_prior < 0.25
    assert pmi.mdmx_biophys_prior > wt.mdmx_biophys_prior


def test_p27a_relief_improves_helix_propensity() -> None:
    wt_h = compute_helix_propensity("SQETFSDLWKLLPEN")
    p27a_h = compute_helix_propensity("SQETFSDLWKLLAEN")
    assert p27a_h > wt_h
    triad_wt = detect_best_triad("SQETFSDLWKLLPEN")
    assert triad_wt.found and triad_wt.p1_res == "F" and triad_wt.p2_res == "W" and triad_wt.p3_res == "L"


def test_curated_library_uniqueness_and_strata() -> None:
    lib = build_curated_library(include_combinatorial=True, n_combinatorial=10, seed=7)
    seqs = [v.sequence for v in lib]
    assert len(seqs) == len(set(seqs))
    assert len(lib) >= 40
    strata = {v.stratum for v in lib}
    assert {"Anchor_Strong", "Anchor_Moderate", "Designed_High", "Designed_Medium", "Designed_GrayZone", "Control_Weak", "Control_Negative"} <= strata
