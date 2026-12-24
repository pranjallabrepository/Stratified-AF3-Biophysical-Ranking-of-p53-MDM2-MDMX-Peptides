"""Rational and stratified p53-derived peptide variant library designer for MDM2 and MDMX."""

from __future__ import annotations

import random
from dataclasses import asdict, dataclass
from typing import Final

from .biophysics import score_peptide_biophysics
from .sequences import BENCHMARK_PEPTIDES, validate_canonical_sequence


@dataclass(frozen=True)
class PeptideVariant:
    """Single peptide candidate with provenance, stratum classification, and biophysics."""

    peptide_id: str
    sequence: str
    scaffold: str
    mutations: str
    stratum: str
    intended_tier: str
    rationale: str
    mdm2_lit_kd_nm: float | None
    mdmx_lit_kd_nm: float | None
    slide9_iptm_mean: float | None
    length: int
    molecular_weight_da: float
    net_charge_ph74_uncapped: float
    net_charge_ph74_capped: float
    isoelectric_point: float
    gravy_hydropathy: float
    helix_propensity_score: float
    internal_proline_count: int
    has_canonical_triad: bool
    triad_motif: str
    triad_anchor_score: float
    mdm2_biophys_prior: float
    mdmx_biophys_prior: float
    dual_target_balance: float
    aggregation_risk_flag: bool
    tryptic_cleavage_sites: int
    solubility_risk_flag: bool

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


def _mutate_15mer(wt_seq: str, subs: dict[int, str], base_pos: int = 15) -> str:
    """Apply 1-based p53 numbering substitutions onto WT p53(15-29)."""
    chars = list(wt_seq)
    for resnum, new_aa in subs.items():
        idx = resnum - base_pos
        if not 0 <= idx < len(chars):
            raise ValueError(f"Position {resnum} out of range for base {base_pos}..{base_pos+len(chars)-1}")
        chars[idx] = new_aa
    return "".join(chars)


def _mutate_12mer(scaffold_seq: str, subs: dict[int, str]) -> str:
    """Apply 1-based substitutions onto a 12-mer peptide scaffold (PMI or pDI)."""
    chars = list(scaffold_seq)
    for pos1, new_aa in subs.items():
        idx = pos1 - 1
        if not 0 <= idx < len(chars):
            raise ValueError(f"12-mer position {pos1} out of range")
        chars[idx] = new_aa
    return "".join(chars)


WT_15_29: Final[str] = BENCHMARK_PEPTIDES["WT_p53_15_29"].sequence
PMI_SEQ: Final[str] = BENCHMARK_PEPTIDES["PMI"].sequence
PDI_SEQ: Final[str] = BENCHMARK_PEPTIDES["pDI"].sequence


def _make_variant(
    peptide_id: str,
    sequence: str,
    scaffold: str,
    mutations: str,
    stratum: str,
    intended_tier: str,
    rationale: str,
    mdm2_lit_kd_nm: float | None = None,
    mdmx_lit_kd_nm: float | None = None,
    slide9_iptm_mean: float | None = None,
) -> PeptideVariant:
    seq = validate_canonical_sequence(sequence)
    bio_dict = score_peptide_biophysics(seq).to_dict()
    bio_dict.pop("sequence", None)
    return PeptideVariant(
        peptide_id=peptide_id,
        sequence=seq,
        scaffold=scaffold,
        mutations=mutations,
        stratum=stratum,
        intended_tier=intended_tier,
        rationale=rationale,
        mdm2_lit_kd_nm=mdm2_lit_kd_nm,
        mdmx_lit_kd_nm=mdmx_lit_kd_nm,
        slide9_iptm_mean=slide9_iptm_mean,
        **bio_dict,  # type: ignore[arg-type]
    )


def build_curated_library(
    include_combinatorial: bool = True,
    n_combinatorial: int = 12,
    seed: int = 42,
) -> list[PeptideVariant]:
    """Build a curated, sequence-unique, stratified p53–MDM2/MDMX peptide library."""
    variants: list[PeptideVariant] = [
        # 1. Anchors & Proposal Controls
        _make_variant(
            "PMI", PMI_SEQ, "PMI", "WT_PMI", "Anchor_Strong", "High",
            "Phage-display dual MDM2/MDMX nanomolar standard (Pazgier et al., PNAS 2009; Proposal Slide 9)",
            mdm2_lit_kd_nm=3.4, mdmx_lit_kd_nm=4.2, slide9_iptm_mean=0.844,
        ),
        _make_variant(
            "pDI", PDI_SEQ, "pDI", "WT_pDI", "Anchor_Strong", "High",
            "Dual-inhibitor crystal peptide 3FDO (Phan et al., JBC 2010)",
            mdm2_lit_kd_nm=3.6, mdmx_lit_kd_nm=6.1,
        ),
        _make_variant(
            "pDIQ", BENCHMARK_PEPTIDES["pDIQ"].sequence, "pDI", "L1A_Q10L", "Anchor_Strong", "High",
            "Helix-stabilized pDI derivative (PDB 3JZR; Rasafar et al. 2020)",
            mdm2_lit_kd_nm=8.0, mdmx_lit_kd_nm=110.0,
        ),
        _make_variant(
            "WT_p53_15_29", WT_15_29, "p53_15_29", "WT", "Anchor_Moderate", "Moderate",
            "Canonical human p53 TAD1 15-29 reference (PDB 1YCR; Proposal Slide 8-9)",
            mdm2_lit_kd_nm=140.0, mdmx_lit_kd_nm=270.0, slide9_iptm_mean=0.746,
        ),
        _make_variant(
            "WT_p53_17_28", BENCHMARK_PEPTIDES["WT_p53_17_28"].sequence, "p53_17_28", "WT_12mer", "Anchor_Moderate", "Moderate",
            "Minimal 12-mer WT p53(17-28) reference highlighting terminal truncation penalty",
            mdm2_lit_kd_nm=460.0, mdmx_lit_kd_nm=655.0,
        ),
        _make_variant(
            "p53_3A_mutant", BENCHMARK_PEPTIDES["p53_3A_mutant"].sequence, "p53_15_29", "F19A/W23A/L26A",
            "Control_Negative", "NonBinder",
            "Triad-ablated triple-Ala control (Proposal Slide 9; Kashima et al. 2017)",
            slide9_iptm_mean=0.348,
        ),
        _make_variant(
            "Scrambled_p53_control", BENCHMARK_PEPTIDES["Scrambled_p53_control"].sequence, "Scrambled", "SCRAMBLED_01",
            "Control_Negative", "NonBinder",
            "Exact amino-acid composition scramble of WT p53(15-29) destroying triad spacing",
            slide9_iptm_mean=0.352,
        ),
        _make_variant(
            "PMI_3A_mutant", _mutate_12mer(PMI_SEQ, {3: "A", 7: "A", 10: "A"}), "PMI", "F3A/W7A/L10A",
            "Control_Negative", "NonBinder",
            "Triad-ablated PMI negative control paired cleanly against 12-mer PMI",
        ),
        # 2. Designed High-Affinity Rational Upgrades (Helicity & Cation-Pi / Secondary Pocket)
        _make_variant(
            "p53_P27A", _mutate_15mer(WT_15_29, {27: "A"}), "p53_15_29", "P27A", "Designed_High", "High",
            "Eliminates helix-breaking Pro27, lowering unbound conformational entropy -TdS (PMC12624572)",
        ),
        _make_variant(
            "p53_P27S", _mutate_15mer(WT_15_29, {27: "S"}), "p53_15_29", "P27S", "Designed_High", "High",
            "Replaces Pro27 with polar Ser preserving C-terminal helicity & Tyr100/Tyr99 H-bond",
        ),
        _make_variant(
            "p53_L22Y", _mutate_15mer(WT_15_29, {22: "Y"}), "p53_15_29", "L22Y", "Designed_High", "High",
            "Grafts PMI Tyr6 pharmacophore for Lys94/Lys93 cation-pi and Gln72 water-bridge contacts",
        ),
        _make_variant(
            "p53_L22Y_P27A", _mutate_15mer(WT_15_29, {22: "Y", 27: "A"}), "p53_15_29", "L22Y/P27A", "Designed_High", "High",
            "Synergistic cation-pi (L22Y) + C-terminal helix extension (P27A) double upgrade",
        ),
        _make_variant(
            "p53_L22Y_P27S", _mutate_15mer(WT_15_29, {22: "Y", 27: "S"}), "p53_15_29", "L22Y/P27S", "Designed_High", "High",
            "Dual MDM2/MDMX rational design pairing L22Y pocket contact and P27S helicity",
        ),
        _make_variant(
            "p53_D21E_L22Y_P27S", _mutate_15mer(WT_15_29, {21: "E", 22: "Y", 27: "S"}), "p53_15_29", "D21E/L22Y/P27S",
            "Designed_High", "High",
            "Replaces Asp21 with Glu to strengthen i->i+4 intramolecular helicity alongside L22Y/P27S",
        ),
        _make_variant(
            "p53_T18L_L22Y_P27A", _mutate_15mer(WT_15_29, {18: "L", 22: "Y", 27: "A"}), "p53_15_29", "T18L/L22Y/P27A",
            "Designed_High", "High",
            "N-terminal helical packing stabilization paired with L22Y/P27A",
        ),
        _make_variant(
            "pDI_E4W", _mutate_12mer(PDI_SEQ, {4: "W"}), "pDI", "E4W", "Designed_High", "High",
            "Literature-prioritized pDIm1 analog strengthening MDM2/MDMX hydrophobic contacts (PMC7351717)",
        ),
        _make_variant(
            "pDI_T11M", _mutate_12mer(PDI_SEQ, {11: "M"}), "pDI", "T11M", "Designed_High", "High",
            "Literature-prioritized pDIm2 analog enhancing C-terminal MDMX complementarity (PMC7351717)",
        ),
        _make_variant(
            "pDI_E4W_T11M", _mutate_12mer(PDI_SEQ, {4: "W", 11: "M"}), "pDI", "E4W/T11M", "Designed_High", "High",
            "Double mutant pDIdm targeting balanced MDM2/MDMX potency & helicity",
        ),
        _make_variant(
            "PMI_N8A", _mutate_12mer(PMI_SEQ, {8: "A"}), "PMI", "N8A", "Designed_High", "High",
            "Sub-nanomolar non-contact helical agonist (Li et al., JMB 2010: Kd 0.49 nM MDM2 / 2.4 nM MDMX)",
            mdm2_lit_kd_nm=0.49, mdmx_lit_kd_nm=2.4,
        ),
        # 3. Designed Medium-Strength Flanking & Electrostatic Variants
        _make_variant(
            "p53_S20E", _mutate_15mer(WT_15_29, {20: "E"}), "p53_15_29", "S20E", "Designed_Medium", "Moderate",
            "Solvent-exposed polar helix-favoring substitution improving aqueous solubility",
        ),
        _make_variant(
            "p53_S20K", _mutate_15mer(WT_15_29, {20: "K"}), "p53_15_29", "S20K", "Designed_Medium", "Moderate",
            "Cationic solvent-face modification evaluating electrostatic tolerance and net-charge shift",
        ),
        _make_variant(
            "p53_K24E", _mutate_15mer(WT_15_29, {24: "E"}), "p53_15_29", "K24E", "Designed_Medium", "Moderate",
            "Charge reversal at solvent position 24 removing a tryptic cleavage site",
        ),
        _make_variant(
            "p53_K24R", _mutate_15mer(WT_15_29, {24: "R"}), "p53_15_29", "K24R", "Designed_Medium", "Moderate",
            "Conservative basic substitution preserving dipole while probing side-chain H-bonding",
        ),
        _make_variant(
            "p53_E28Q", _mutate_15mer(WT_15_29, {28: "Q"}), "p53_15_29", "E28Q", "Designed_Medium", "Moderate",
            "Neutralizes C-terminal negative charge to reduce electrostatic repulsion near cleft exit",
        ),
        _make_variant(
            "p53_L25A", _mutate_15mer(WT_15_29, {25: "A"}), "p53_15_29", "L25A", "Designed_Medium", "Moderate",
            "Non-triad alanine variant checking tolerance of pocket-adjacent hydrophobic removal",
        ),
        _make_variant(
            "p53_D21N", _mutate_15mer(WT_15_29, {21: "N"}), "p53_15_29", "D21N", "Designed_Medium", "Moderate",
            "Neutral amide replacement modulating helix N-cap dipolar interactions",
        ),
        # 4. Fine Point-Mutant Gray-Zone Panel (Stress-Tests Cia et al. 2026 Fine-Ranking Blind Spot)
        _make_variant(
            "p53_F19Y", _mutate_15mer(WT_15_29, {19: "Y"}), "p53_15_29", "F19Y", "Designed_GrayZone", "GrayZone",
            "Subtle Phe19 pocket para-hydroxyl steric probe (tests AF3 subtle mutant calibration)",
        ),
        _make_variant(
            "p53_F19L", _mutate_15mer(WT_15_29, {19: "L"}), "p53_15_29", "F19L", "Designed_GrayZone", "GrayZone",
            "Conservative hydrophobic shrinkage in Phe19 subpocket",
        ),
        _make_variant(
            "p53_W23F", _mutate_15mer(WT_15_29, {23: "F"}), "p53_15_29", "W23F", "Designed_GrayZone", "GrayZone",
            "Removes Trp23 indole N-H bond to MDM2 Leu54 backbone carbonyl while preserving aromaticity",
        ),
        _make_variant(
            "p53_W23Y", _mutate_15mer(WT_15_29, {23: "Y"}), "p53_15_29", "W23Y", "Designed_GrayZone", "GrayZone",
            "Introduces buried phenolic OH inside hydrophobic Trp23 cleft",
        ),
        _make_variant(
            "p53_L26I", _mutate_15mer(WT_15_29, {26: "I"}), "p53_15_29", "L26I", "Designed_GrayZone", "GrayZone",
            "Beta-branched isomer at Leu26 testing subtle steric specificity between MDM2 & MDMX",
        ),
        _make_variant(
            "p53_L26V", _mutate_15mer(WT_15_29, {26: "V"}), "p53_15_29", "L26V", "Designed_GrayZone", "GrayZone",
            "Subtle methylene contraction in Leu26 subpocket",
        ),
        _make_variant(
            "p53_L26F", _mutate_15mer(WT_15_29, {26: "F"}), "p53_15_29", "L26F", "Designed_GrayZone", "GrayZone",
            "Aromatic expansion in Leu26 pocket potentially selective for wider MDM2 vs MDMX pocket",
        ),
        _make_variant(
            "PMI_Y6L", _mutate_12mer(PMI_SEQ, {6: "L"}), "PMI", "Y6L", "Designed_GrayZone", "Moderate",
            "Reverts PMI Tyr6 back to p53-like Leu to isolate the cation-pi Tyr6 contribution",
        ),
        # 5. Single-Hotspot & Partial Decoys (Anti-Selection-Bias Low/Weak Range Anchors)
        _make_variant(
            "p53_F19A", _mutate_15mer(WT_15_29, {19: "A"}), "p53_15_29", "F19A", "Control_Weak", "Weak",
            "Single Phe19 pocket knockout leaving Trp23/Leu26 intact to calibrate partial affinity drop",
        ),
        _make_variant(
            "p53_W23A", _mutate_15mer(WT_15_29, {23: "A"}), "p53_15_29", "W23A", "Control_Weak", "Weak",
            "Central Trp23 knockout (strongest single-point loss control)",
        ),
        _make_variant(
            "p53_L26A", _mutate_15mer(WT_15_29, {26: "A"}), "p53_15_29", "L26A", "Control_Weak", "Weak",
            "C-terminal Leu26 knockout leaving N-terminal Phe19/Trp23 engaged",
        ),
        _make_variant(
            "p53_W23G", _mutate_15mer(WT_15_29, {23: "G"}), "p53_15_29", "W23G", "Control_Weak", "NonBinder",
            "Combines Trp23 ablation with helix-destabilizing glycine kink",
        ),
    ]

    if include_combinatorial and n_combinatorial > 0:
        extra = generate_combinatorial_variants(
            n_variants=n_combinatorial,
            seed=seed,
            existing_sequences={v.sequence for v in variants},
        )
        variants.extend(extra)

    # Deduplicate by sequence while preserving order
    seen: set[str] = set()
    unique: list[PeptideVariant] = []
    for v in variants:
        if v.sequence not in seen:
            seen.add(v.sequence)
            unique.append(v)
    return unique


def generate_combinatorial_variants(
    n_variants: int = 12,
    seed: int = 42,
    existing_sequences: set[str] | None = None,
) -> list[PeptideVariant]:
    """Generate randomized multi-position p53(15-29) variants spanning flanking & core choices."""
    rng = random.Random(seed)
    used = set(existing_sequences or set())
    generated: list[PeptideVariant] = []

    flanking_pool: dict[int, tuple[str, ...]] = {
        17: ("E", "L", "Q"),
        18: ("T", "S", "L", "A"),
        20: ("S", "E", "A", "Q", "K"),
        21: ("D", "E", "H"),
        22: ("L", "Y", "V"),
        24: ("K", "E", "Q", "A", "R"),
        25: ("L", "A", "Q"),
        27: ("P", "A", "S", "L"),
        28: ("E", "S", "Q"),
    }
    triad_pool: dict[int, tuple[str, ...]] = {
        19: ("F", "Y", "L"),
        23: ("W", "F", "Y"),
        26: ("L", "I", "V"),
    }

    attempts = 0
    while len(generated) < n_variants and attempts < 500:
        attempts += 1
        subs: dict[int, str] = {}
        # Pick 2-3 flanking mutations plus 0-1 core triad subtle permutation
        n_flank = rng.choice([2, 3])
        for pos in rng.sample(list(flanking_pool.keys()), k=n_flank):
            cand_aa = rng.choice(flanking_pool[pos])
            if cand_aa != WT_15_29[pos - 15]:
                subs[pos] = cand_aa
        if rng.random() < 0.45:
            pos = rng.choice(list(triad_pool.keys()))
            cand_aa = rng.choice(triad_pool[pos])
            if cand_aa != WT_15_29[pos - 15]:
                subs[pos] = cand_aa
        if not subs:
            continue
        seq = _mutate_15mer(WT_15_29, subs)
        if seq in used:
            continue
        used.add(seq)
        mut_str = "/".join(f"{WT_15_29[p-15]}{p}{aa}" for p, aa in sorted(subs.items()))
        # Categorize stratum cleanly using motif/core state
        has_native_triad = all(pos not in subs for pos in (19, 23, 26))
        if has_native_triad and subs.get(27) in {"A", "S", "L"}:
            stratum = "Designed_High"
            tier = "High"
        elif has_native_triad:
            stratum = "Designed_Medium"
            tier = "Moderate"
        else:
            stratum = "Designed_GrayZone"
            tier = "GrayZone"

        vid = f"p53_comb_{len(generated)+1:02d}"
        generated.append(
            _make_variant(
                peptide_id=vid,
                sequence=seq,
                scaffold="p53_15_29",
                mutations=mut_str,
                stratum=stratum,
                intended_tier=tier,
                rationale=f"Deterministic combinatorial screen candidate ({mut_str})",
            )
        )
    return generated
