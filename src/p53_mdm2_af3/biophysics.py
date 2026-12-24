"""Biophysical sequence, anchor-pharmacophore, helix propensity, and developability scoring."""

from __future__ import annotations

import math
import re
from dataclasses import asdict, dataclass
from typing import Final

from .sequences import BENCHMARK_PEPTIDES, validate_canonical_sequence

# Kyte-Doolittle hydropathy values
KYTE_DOOLITTLE: Final[dict[str, float]] = {
    "A": 1.8, "C": 2.5, "D": -3.5, "E": -3.5, "F": 2.8,
    "G": -0.4, "H": -3.2, "I": 4.5, "K": -3.9, "L": 3.8,
    "M": 1.9, "N": -3.5, "P": -1.6, "Q": -3.5, "R": -4.5,
    "S": -0.8, "T": -0.7, "V": 4.2, "W": -0.9, "Y": -1.3,
}

# Empirical Pace-Scholz conformational alpha-helix propensity penalty (kcal/mol; lower = stronger helix)
# Converted to intrinsic propensity score: (1.0 - penalty) so higher is more helical.
PACE_SCHOLZ_PENALTY: Final[dict[str, float]] = {
    "A": 0.00, "L": 0.21, "R": 0.21, "M": 0.24, "K": 0.26,
    "Q": 0.39, "E": 0.40, "I": 0.41, "W": 0.49, "S": 0.50,
    "Y": 0.53, "F": 0.54, "V": 0.61, "H": 0.61, "N": 0.65,
    "T": 0.66, "C": 0.68, "D": 0.69, "G": 1.00, "P": 3.16,
}

# pKa values for Henderson-Hasselbalch net charge & pI estimation (EMBOSS / Lehninger standard)
SIDECHAIN_PKA: Final[dict[str, tuple[str, float]]] = {
    "D": ("acid", 3.9),
    "E": ("acid", 4.1),
    "C": ("acid", 8.3),
    "Y": ("acid", 10.1),
    "H": ("base", 6.0),
    "K": ("base", 10.5),
    "R": ("base", 12.5),
}

# Pharmacophore triad alignment regex: F/Y/W at pocket-1, X3, W/Y/F at pocket-2, X2, L/I/F/V/M at pocket-3
CANONICAL_TRIAD_REGEX: Final[re.Pattern[str]] = re.compile(
    r"([FYW]).{3}([WYF]).{2}([LVMFI])"
)
STRICT_WT_LIKE_TRIAD: Final[re.Pattern[str]] = re.compile(
    r"(F).{3}(W).{2}([LVI])"
)

# Position-weighted pocket compatibility scores (grounded in 1YCR / 3EQS / 3FDO / PMC7351717 SAR)
POCKET1_SCORE: Final[dict[str, float]] = {"F": 1.00, "Y": 0.65, "W": 0.45, "L": 0.25, "I": 0.20, "M": 0.20}
POCKET2_SCORE: Final[dict[str, float]] = {"W": 1.00, "Y": 0.45, "F": 0.35}
POCKET3_SCORE: Final[dict[str, float]] = {"L": 1.00, "I": 0.72, "F": 0.75, "V": 0.62, "M": 0.65, "W": 0.55}


@dataclass(frozen=True)
class TriadMatch:
    """Best aligned triad window matching the MDM2/MDMX (F19 - W23 - L26) cleft geometry."""

    found: bool
    start_idx_0: int
    p1_res: str
    p2_res: str
    p3_res: str
    l22_res: str | None
    c_cap_pos27_res: str | None
    c_tail_res: str | None
    triad_motif: str
    pocket1_score: float
    pocket2_score: float
    pocket3_score: float
    secondary_fit_bonus: float


@dataclass(frozen=True)
class PeptideBiophysics:
    """Complete biophysical and developability profile for a peptide sequence."""

    sequence: str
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


RESIDUE_WEIGHTS: Final[dict[str, float]] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
}


def compute_net_charge(sequence: str, ph: float = 7.4, capped: bool = False) -> float:
    """Estimate peptide net charge at given pH using Henderson-Hasselbalch equilibria."""
    charge = 0.0
    if not capped:
        # Uncapped N-terminal amine (pKa 8.0) and C-terminal carboxyl (pKa 3.1)
        charge += 1.0 / (1.0 + 10.0 ** (ph - 8.0))
        charge -= 1.0 / (1.0 + 10.0 ** (3.1 - ph))
    for aa in sequence:
        if aa in SIDECHAIN_PKA:
            kind, pka = SIDECHAIN_PKA[aa]
            if kind == "base":
                charge += 1.0 / (1.0 + 10.0 ** (ph - pka))
            else:
                charge -= 1.0 / (1.0 + 10.0 ** (pka - ph))
    return float(charge)


def compute_isoelectric_point(sequence: str, capped: bool = False) -> float:
    """Compute isoelectric point via bisection over pH 0..14."""
    low, high = 0.0, 14.0
    for _ in range(40):
        mid = 0.5 * (low + high)
        if compute_net_charge(sequence, ph=mid, capped=capped) > 0:
            low = mid
        else:
            high = mid
    return round(0.5 * (low + high), 3)


def compute_helix_propensity(sequence: str) -> float:
    """Compute normalized intrinsic alpha-helix propensity score in [0, 1]."""
    n = len(sequence)
    penalties: list[float] = []
    for idx, aa in enumerate(sequence):
        base_pen = PACE_SCHOLZ_PENALTY[aa]
        # Internal prolines (not N-terminal residue or final capping position) severely disrupt helix propagation
        if aa == "P" and 1 <= idx <= n - 3:
            base_pen = 3.5
        elif aa == "P" and idx >= n - 2:
            # Terminal proline can participate in hydrophobic lid contact (as in PMI Pro12) with milder helical penalty
            base_pen = 0.65
        penalties.append(base_pen)
    mean_penalty = sum(penalties) / max(n, 1)
    # Map mean penalty (~0.25 for strong helix up to >1.5 for proline-broken) cleanly to (0, 1]
    score = math.exp(-0.9 * max(0.0, mean_penalty - 0.15))
    return float(max(0.0, min(1.0, score)))


def detect_best_triad(sequence: str) -> TriadMatch:
    """Scan all 8-residue windows (i, i+4, i+7) for optimal pocket triad alignment."""
    best: TriadMatch | None = None
    best_total = -1.0
    n = len(sequence)
    for i in range(0, max(0, n - 7)):
        p1 = sequence[i]
        p2 = sequence[i + 4]
        p3 = sequence[i + 7]
        s1 = POCKET1_SCORE.get(p1, 0.0)
        s2 = POCKET2_SCORE.get(p2, 0.0)
        s3 = POCKET3_SCORE.get(p3, 0.0)
        if s1 == 0.0 or s2 == 0.0 or s3 == 0.0:
            continue
        l22 = sequence[i + 3] if i + 3 < n else None
        p27 = sequence[i + 8] if i + 8 < n else None
        c_tail = sequence[i + 9] if i + 9 < n else None
        bonus = 0.0
        # Position i+3 corresponds to p53 Leu22 / PMI Tyr6 (cation-pi with Lys94/Lys93 + pocket packing)
        if l22 == "Y":
            bonus += 0.18
        elif l22 in {"W", "H", "F"}:
            bonus += 0.10
        elif l22 == "L":
            bonus += 0.05
        # Position i+8 corresponds to p53 Pro27 / PMI Leu11 (helix extension when replaced by S/A/L/T)
        if p27 in {"A", "L", "S", "E", "T"}:
            bonus += 0.12
        elif p27 == "P":
            bonus -= 0.08
        # Position i+9 corresponds to PMI Pro12 / pDI Ser12 pocket engagement
        if c_tail in {"P", "S", "L"}:
            bonus += 0.06
        total = (0.35 * s1 + 0.40 * s2 + 0.25 * s3) + bonus
        if total > best_total:
            best_total = total
            best = TriadMatch(
                found=True,
                start_idx_0=i,
                p1_res=p1,
                p2_res=p2,
                p3_res=p3,
                l22_res=l22,
                c_cap_pos27_res=p27,
                c_tail_res=c_tail,
                triad_motif=f"{p1}@{i+1}-{p2}@{i+5}-{p3}@{i+8}",
                pocket1_score=s1,
                pocket2_score=s2,
                pocket3_score=s3,
                secondary_fit_bonus=bonus,
            )
    if best is None:
        return TriadMatch(
            found=False,
            start_idx_0=-1,
            p1_res="-",
            p2_res="-",
            p3_res="-",
            l22_res=None,
            c_cap_pos27_res=None,
            c_tail_res=None,
            triad_motif="NONE",
            pocket1_score=0.0,
            pocket2_score=0.0,
            pocket3_score=0.0,
            secondary_fit_bonus=0.0,
        )
    return best


def score_peptide_biophysics(sequence: str) -> PeptideBiophysics:
    """Compute biophysical properties and structure-free MDM2/MDMX prior compatibility."""
    seq = validate_canonical_sequence(sequence)
    n = len(seq)
    mw = sum(RESIDUE_WEIGHTS[aa] for aa in seq) + 18.0153
    gravy = sum(KYTE_DOOLITTLE[aa] for aa in seq) / n
    net_uncapped = compute_net_charge(seq, ph=7.4, capped=False)
    net_capped = compute_net_charge(seq, ph=7.4, capped=True)
    pi = compute_isoelectric_point(seq, capped=False)
    helix_score = compute_helix_propensity(seq)
    internal_pro = sum(1 for idx, aa in enumerate(seq) if aa == "P" and 1 <= idx <= n - 2)

    triad = detect_best_triad(seq)
    # Triad geometric product guarantees that losing any one essential hotspot (F19, W23, L26) severely penalizes binding
    if triad.found:
        triad_core = (triad.pocket1_score * triad.pocket2_score * triad.pocket3_score) ** (1.0 / 3.0)
        triad_score = max(0.0, min(1.0, 0.78 * triad_core + 0.55 * triad.secondary_fit_bonus))
    else:
        triad_core = 0.0
        triad_score = 0.0

    # MDM2 hydrophobic cleft tolerates slightly bulkier C-terminal sidechains than MDMX (His96 vs Pro95 steric shift)
    mdmx_c_penalty = 0.0
    if triad.found and triad.c_cap_pos27_res in {"W", "Y", "F"}:
        mdmx_c_penalty += 0.07
    if triad.found and triad.p3_res in {"F", "W"}:
        mdmx_c_penalty += 0.04

    mdm2_prior = max(
        0.0,
        min(1.0, 0.65 * triad_score + 0.25 * (helix_score if triad.found else 0.15 * helix_score) + 0.10 * (1.0 if -1.2 <= gravy <= 0.8 else 0.5)),
    )
    # Dual MDMX affinity particularly rewards Y at L22 (PMI/pDI Tyr6) + compact helix
    mdmx_bonus = 0.05 if (triad.found and triad.l22_res == "Y") else 0.0
    mdmx_prior = max(
        0.0,
        min(1.0, mdm2_prior - mdmx_c_penalty + mdmx_bonus - (0.04 if not triad.l22_res == "Y" and triad.found else 0.0)),
    )
    dual_balance = min(mdm2_prior, mdmx_prior)

    aggregation_flag = gravy > 0.6 or sum(seq.count(x) for x in "FWYILV") / n > 0.58
    solubility_flag = abs(net_capped) < 0.5 and gravy > 0.2
    tryptic_sites = sum(1 for idx, aa in enumerate(seq[:-1]) if aa in {"K", "R"} and seq[idx + 1] != "P")

    return PeptideBiophysics(
        sequence=seq,
        length=n,
        molecular_weight_da=round(mw, 2),
        net_charge_ph74_uncapped=round(net_uncapped, 3),
        net_charge_ph74_capped=round(net_capped, 3),
        isoelectric_point=pi,
        gravy_hydropathy=round(gravy, 3),
        helix_propensity_score=round(helix_score, 4),
        internal_proline_count=internal_pro,
        has_canonical_triad=triad.found,
        triad_motif=triad.triad_motif,
        triad_anchor_score=round(triad_score, 4),
        mdm2_biophys_prior=round(mdm2_prior, 4),
        mdmx_biophys_prior=round(mdmx_prior, 4),
        dual_target_balance=round(dual_balance, 4),
        aggregation_risk_flag=aggregation_flag,
        tryptic_cleavage_sites=tryptic_sites,
        solubility_risk_flag=solubility_flag,
    )


def summarize_benchmarks_biophysics() -> list[dict[str, object]]:
    """Evaluate all literature/proposal benchmark peptides via sequence biophysics."""
    rows: list[dict[str, object]] = []
    for pep in BENCHMARK_PEPTIDES.values():
        prof = score_peptide_biophysics(pep.sequence).to_dict()
        prof["peptide_id"] = pep.peptide_id
        prof["role"] = pep.role
        prof["mdm2_kd_nm"] = pep.mdm2_kd_nm
        prof["mdmx_kd_nm"] = pep.mdmx_kd_nm
        prof["slide9_iptm_mean"] = pep.slide9_iptm_mean
        rows.append(prof)
    return rows
