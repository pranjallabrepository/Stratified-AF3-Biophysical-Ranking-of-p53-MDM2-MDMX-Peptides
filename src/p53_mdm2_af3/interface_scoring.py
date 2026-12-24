"""Interface quality & geometry scoring: ipSAE, ipSAE2, pDockQ2, LIS, pocket engagement, and clashes."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any, Sequence

import numpy as np

from .af3_io import MmcifAtom, ParsedAF3Sample


def _tm_d0(n_res: int, d0_min: float = 1.0) -> float:
    """Dunbrack / TM-score length-dependent normalization scale d0(n)."""
    val = 1.24 * ((max(int(n_res), 15) - 15) ** (1.0 / 3.0)) - 1.8
    return max(float(d0_min), float(val))


def compute_ipsae(
    pae: np.ndarray,
    token_chain_ids: Sequence[str],
    chain_a: str = "A",
    chain_b: str = "B",
    pae_cutoff: float = 10.0,
) -> dict[str, float]:
    """Compute Dunbrack ipSAE, ipSAE2, and ipSAE_d0dom metrics between chains A and B."""
    if pae.size == 0 or not token_chain_ids:
        return {
            "ipsae_a_to_b": 0.0,
            "ipsae_b_to_a": 0.0,
            "ipsae_min": 0.0,
            "ipsae_max": 0.0,
            "ipsae2_min": 0.0,
            "ipsae2_max": 0.0,
            "ipsae_d0dom_min": 0.0,
            "ipsae_d0dom_max": 0.0,
            "n_dom_residues": 0,
            "min_pae": 31.75,
            "mean_confident_pae": 31.75,
        }

    chains = np.asarray(list(token_chain_ids))
    idx_a = np.where(chains == chain_a)[0]
    idx_b = np.where(chains == chain_b)[0]
    if idx_a.size == 0 or idx_b.size == 0:
        raise ValueError(f"Chain IDs '{chain_a}' and/or '{chain_b}' not found in token_chain_ids.")

    sub_ab = pae[np.ix_(idx_a, idx_b)]
    sub_ba = pae[np.ix_(idx_b, idx_a)]

    valid_ab = sub_ab < pae_cutoff
    valid_ba = sub_ba < pae_cutoff

    n_a_active = int(np.sum(np.any(valid_ab, axis=1) | np.any(valid_ba, axis=0)))
    n_b_active = int(np.sum(np.any(valid_ab, axis=0) | np.any(valid_ba, axis=1)))
    n_dom = n_a_active + n_b_active

    def _dir_score(sub: np.ndarray, valid: np.ndarray, d0_min: float, fixed_n: int | None = None) -> float:
        best = 0.0
        for row_idx in range(sub.shape[0]):
            mask = valid[row_idx]
            n_i = int(np.sum(mask))
            if n_i == 0:
                continue
            d0 = _tm_d0(fixed_n if fixed_n is not None else n_i, d0_min=d0_min)
            vals = 1.0 / (1.0 + (sub[row_idx, mask] / d0) ** 2)
            s = float(np.mean(vals))
            if s > best:
                best = s
        return best

    s_ab = _dir_score(sub_ab, valid_ab, d0_min=1.0)
    s_ba = _dir_score(sub_ba, valid_ba, d0_min=1.0)
    s2_ab = _dir_score(sub_ab, valid_ab, d0_min=2.0)
    s2_ba = _dir_score(sub_ba, valid_ba, d0_min=2.0)
    dom_ab = _dir_score(sub_ab, valid_ab, d0_min=1.0, fixed_n=max(n_dom, 1))
    dom_ba = _dir_score(sub_ba, valid_ba, d0_min=1.0, fixed_n=max(n_dom, 1))

    all_inter = np.concatenate([sub_ab.ravel(), sub_ba.ravel()])
    conf_inter = all_inter[all_inter < pae_cutoff]
    min_pae = float(np.min(all_inter))
    mean_conf_pae = float(np.mean(conf_inter)) if conf_inter.size > 0 else float(np.mean(all_inter))

    return {
        "ipsae_a_to_b": round(s_ab, 5),
        "ipsae_b_to_a": round(s_ba, 5),
        "ipsae_min": round(min(s_ab, s_ba), 5),
        "ipsae_max": round(max(s_ab, s_ba), 5),
        "ipsae2_min": round(min(s2_ab, s2_ba), 5),
        "ipsae2_max": round(max(s2_ab, s2_ba), 5),
        "ipsae_d0dom_min": round(min(dom_ab, dom_ba), 5),
        "ipsae_d0dom_max": round(max(dom_ab, dom_ba), 5),
        "n_dom_residues": int(n_dom),
        "min_pae": round(min_pae, 4),
        "mean_confident_pae": round(mean_conf_pae, 4),
    }


def compute_lis(
    pae: np.ndarray,
    token_chain_ids: Sequence[str],
    chain_a: str = "A",
    chain_b: str = "B",
    pae_cutoff: float = 12.0,
) -> dict[str, float]:
    """Compute Local Interaction Score (Kim et al., 2024) across interchain pairs with PAE < cutoff."""
    if pae.size == 0 or not token_chain_ids:
        return {"lis": 0.0, "n_lis_pairs": 0}
    chains = np.asarray(list(token_chain_ids))
    idx_a = np.where(chains == chain_a)[0]
    idx_b = np.where(chains == chain_b)[0]
    if idx_a.size == 0 or idx_b.size == 0:
        raise ValueError(f"Chain IDs '{chain_a}' and/or '{chain_b}' missing.")

    sub_ab = pae[np.ix_(idx_a, idx_b)]
    sub_ba = pae[np.ix_(idx_b, idx_a)]
    inter = np.concatenate([sub_ab.ravel(), sub_ba.ravel()])
    mask = inter < pae_cutoff
    if not np.any(mask):
        return {"lis": 0.0, "n_lis_pairs": 0}
    lis = float(np.mean((pae_cutoff - inter[mask]) / pae_cutoff))
    return {"lis": round(lis, 5), "n_lis_pairs": int(np.sum(mask))}


def _residue_repr_atoms(
    atoms: Sequence[MmcifAtom], chain_id: str
) -> tuple[list[int], np.ndarray, np.ndarray]:
    """Extract ordered (res_ids, CB/CA coords, residue_plddt) for one protein chain."""
    by_res: dict[int, dict[str, MmcifAtom]] = {}
    all_plddts: dict[int, list[float]] = {}
    for atom in atoms:
        if atom.chain_id != chain_id:
            continue
        by_res.setdefault(atom.res_id, {})[atom.atom_name] = atom
        all_plddts.setdefault(atom.res_id, []).append(atom.plddt)

    res_ids = sorted(by_res.keys())
    coords: list[list[float]] = []
    plddts: list[float] = []
    for rid in res_ids:
        res_atoms = by_res[rid]
        rep = res_atoms.get("CB") or res_atoms.get("CA")
        if rep is None:
            rep = next(iter(res_atoms.values()))
        coords.append([rep.x, rep.y, rep.z])
        if "CA" in res_atoms:
            plddts.append(float(res_atoms["CA"].plddt))
        else:
            plddts.append(float(np.mean(all_plddts[rid])))

    if not res_ids:
        return [], np.zeros((0, 3), dtype=float), np.zeros((0,), dtype=float)
    return res_ids, np.asarray(coords, dtype=float), np.asarray(plddts, dtype=float)


def compute_pdockq2(
    atoms: Sequence[MmcifAtom],
    pae: np.ndarray,
    token_chain_ids: Sequence[str],
    chain_a: str = "A",
    chain_b: str = "B",
    contact_cutoff: float = 8.0,
    d0: float = 10.0,
    l_param: float = 1.31,
    k_param: float = 0.075,
    x0_param: float = 84.733,
    b_param: float = 0.005,
) -> dict[str, float]:
    """Compute Predicted DockQ v2 (Zhu et al., Bioinformatics 2023) using CB(CA-Gly) < 8 Å contacts."""
    res_a, coords_a, plddt_a = _residue_repr_atoms(atoms, chain_a)
    res_b, coords_b, plddt_b = _residue_repr_atoms(atoms, chain_b)
    if len(res_a) == 0 or len(res_b) == 0 or pae.size == 0:
        return {
            "pdockq2_chain_a": 0.0,
            "pdockq2_chain_b": 0.0,
            "pdockq2_min": 0.0,
            "pdockq2_max": 0.0,
            "n_cb_contacts": 0,
            "interface_plddt_a": 0.0,
            "interface_plddt_b": 0.0,
        }

    chains = np.asarray(list(token_chain_ids))
    tok_a = np.where(chains == chain_a)[0]
    tok_b = np.where(chains == chain_b)[0]
    if tok_a.size != len(res_a) or tok_b.size != len(res_b):
        # Fallback if token lengths match resolved residue count prefix/alignment
        n_ra = min(tok_a.size, len(res_a))
        n_rb = min(tok_b.size, len(res_b))
        tok_a, coords_a, plddt_a = tok_a[:n_ra], coords_a[:n_ra], plddt_a[:n_ra]
        tok_b, coords_b, plddt_b = tok_b[:n_rb], coords_b[:n_rb], plddt_b[:n_rb]

    diff = coords_a[:, None, :] - coords_b[None, :, :]
    dists = np.linalg.norm(diff, axis=-1)
    contact_i, contact_j = np.where(dists <= contact_cutoff)
    n_contacts = int(contact_i.size)
    if n_contacts == 0:
        return {
            "pdockq2_chain_a": 0.0,
            "pdockq2_chain_b": 0.0,
            "pdockq2_min": 0.0,
            "pdockq2_max": 0.0,
            "n_cb_contacts": 0,
            "interface_plddt_a": 0.0,
            "interface_plddt_b": 0.0,
        }

    unique_a = np.unique(contact_i)
    unique_b = np.unique(contact_j)
    mean_plddt_a = float(np.mean(plddt_a[unique_a]))
    mean_plddt_b = float(np.mean(plddt_b[unique_b]))
    mean_plddt_joint = float(np.mean(np.concatenate([plddt_a[unique_a], plddt_b[unique_b]])))

    pae_ab_pairs = pae[tok_a[contact_i], tok_b[contact_j]]
    pae_ba_pairs = pae[tok_b[contact_j], tok_a[contact_i]]

    scaled_ab = float(np.mean(1.0 / (1.0 + (pae_ab_pairs / d0) ** 2)))
    scaled_ba = float(np.mean(1.0 / (1.0 + (pae_ba_pairs / d0) ** 2)))

    def _sigmoid(x_val: float) -> float:
        return float(l_param / (1.0 + math.exp(-k_param * (x_val - x0_param))) + b_param)

    pdq_a = _sigmoid(scaled_ab * mean_plddt_joint)
    pdq_b = _sigmoid(scaled_ba * mean_plddt_joint)

    return {
        "pdockq2_chain_a": round(pdq_a, 5),
        "pdockq2_chain_b": round(pdq_b, 5),
        "pdockq2_min": round(min(pdq_a, pdq_b), 5),
        "pdockq2_max": round(max(pdq_a, pdq_b), 5),
        "n_cb_contacts": n_contacts,
        "interface_plddt_a": round(mean_plddt_a, 3),
        "interface_plddt_b": round(mean_plddt_b, 3),
    }


def compute_structural_interface_features(
    atoms: Sequence[MmcifAtom],
    chain_a: str = "A",
    chain_b: str = "B",
    receptor_pocket_residues: Sequence[int] | None = None,
    heavy_contact_cutoff: float = 4.5,
    clash_cutoff: float = 2.0,
) -> dict[str, float]:
    """Compute heavy-atom contacts, pocket occupancy fraction, clashes, and peptide pLDDT."""
    heavy_a = [a for a in atoms if a.chain_id == chain_a and a.element != "H"]
    heavy_b = [a for a in atoms if a.chain_id == chain_b and a.element != "H"]
    if not heavy_a or not heavy_b:
        return {
            "heavy_atom_contacts": 0,
            "steric_clashes": 0,
            "pocket_engagement_fraction": 0.0,
            "peptide_mean_plddt": 0.0,
        }

    coords_a = np.asarray([[a.x, a.y, a.z] for a in heavy_a], dtype=float)
    coords_b = np.asarray([[b.x, b.y, b.z] for b in heavy_b], dtype=float)
    dists = np.linalg.norm(coords_a[:, None, :] - coords_b[None, :, :], axis=-1)

    contact_a_idx, _ = np.where(dists <= heavy_contact_cutoff)
    heavy_contacts = int(contact_a_idx.size)
    clashes = int(np.sum(dists < clash_cutoff))

    contacted_a_res = {heavy_a[idx].res_id for idx in contact_a_idx}
    if receptor_pocket_residues:
        pocket_set = set(receptor_pocket_residues)
        engaged = len(contacted_a_res & pocket_set) / len(pocket_set)
    else:
        engaged = 0.0

    pep_ca_plddt = [a.plddt for a in heavy_b if a.atom_name == "CA"]
    pep_mean_plddt = float(np.mean(pep_ca_plddt)) if pep_ca_plddt else float(np.mean([a.plddt for a in heavy_b]))

    return {
        "heavy_atom_contacts": heavy_contacts,
        "steric_clashes": clashes,
        "pocket_engagement_fraction": round(engaged, 4),
        "peptide_mean_plddt": round(pep_mean_plddt, 3),
    }


@dataclass(frozen=True)
class ComplexScoreRecord:
    """Unified interface and confidence score record for one predicted sample."""

    job_name: str
    sample_id: str
    af3_iptm: float
    af3_ptm: float
    af3_ranking_score: float
    chain_pair_iptm_ab: float
    chain_pair_iptm_ba: float
    chain_pair_pae_min: float
    fraction_disordered: float
    has_clash: bool
    ipsae_a_to_b: float
    ipsae_b_to_a: float
    ipsae_min: float
    ipsae_max: float
    ipsae2_min: float
    ipsae2_max: float
    ipsae_d0dom_min: float
    ipsae_d0dom_max: float
    n_dom_residues: int
    min_pae: float
    mean_confident_pae: float
    lis: float
    n_lis_pairs: int
    pdockq2_chain_a: float
    pdockq2_chain_b: float
    pdockq2_min: float
    pdockq2_max: float
    n_cb_contacts: int
    interface_plddt_a: float
    interface_plddt_b: float
    heavy_atom_contacts: int
    steric_clashes: int
    pocket_engagement_fraction: float
    peptide_mean_plddt: float
    composite_rank_score: float
    is_synthetic: bool

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


def score_af3_sample(
    sample: ParsedAF3Sample,
    receptor_chain: str = "A",
    peptide_chain: str = "B",
    receptor_pocket_residues: Sequence[int] | None = None,
    is_synthetic: bool = False,
) -> ComplexScoreRecord:
    """Score a parsed AF3 predicted sample using all confidence & structural metrics."""
    s = sample.summary
    iptm = float(s.get("iptm", 0.0) or 0.0)
    ptm = float(s.get("ptm", 0.0) or 0.0)
    ranking_score = float(s.get("ranking_score", 0.0) or 0.0)
    frac_dis = float(s.get("fraction_disordered", 0.0) or 0.0)
    has_clash = bool(s.get("has_clash", False))

    cp_iptm = s.get("chain_pair_iptm")
    cp_pae = s.get("chain_pair_pae_min")
    cp_ab = float(cp_iptm[0][1]) if isinstance(cp_iptm, list) and len(cp_iptm) >= 2 else iptm
    cp_ba = float(cp_iptm[1][0]) if isinstance(cp_iptm, list) and len(cp_iptm) >= 2 else iptm
    cp_pae_min = float(min(cp_pae[0][1], cp_pae[1][0])) if isinstance(cp_pae, list) and len(cp_pae) >= 2 else 31.75

    ipsae = compute_ipsae(sample.pae, sample.token_chain_ids, receptor_chain, peptide_chain)
    lis = compute_lis(sample.pae, sample.token_chain_ids, receptor_chain, peptide_chain)
    pdockq2 = compute_pdockq2(sample.atoms, sample.pae, sample.token_chain_ids, receptor_chain, peptide_chain)
    geom = compute_structural_interface_features(
        sample.atoms,
        chain_a=receptor_chain,
        chain_b=peptide_chain,
        receptor_pocket_residues=receptor_pocket_residues,
    )

    # Composite PAE-first + geometry consensus ranking score in [0, 1]
    composite = (
        0.35 * ipsae["ipsae_min"]
        + 0.25 * pdockq2["pdockq2_min"]
        + 0.20 * lis["lis"]
        + 0.15 * iptm
        + 0.05 * geom["pocket_engagement_fraction"]
        - (0.50 if has_clash or geom["steric_clashes"] > 5 else 0.0)
    )

    return ComplexScoreRecord(
        job_name=sample.job_name,
        sample_id=sample.sample_id,
        af3_iptm=round(iptm, 5),
        af3_ptm=round(ptm, 5),
        af3_ranking_score=round(ranking_score, 5),
        chain_pair_iptm_ab=round(cp_ab, 5),
        chain_pair_iptm_ba=round(cp_ba, 5),
        chain_pair_pae_min=round(cp_pae_min, 4),
        fraction_disordered=round(frac_dis, 4),
        has_clash=has_clash,
        ipsae_a_to_b=ipsae["ipsae_a_to_b"],
        ipsae_b_to_a=ipsae["ipsae_b_to_a"],
        ipsae_min=ipsae["ipsae_min"],
        ipsae_max=ipsae["ipsae_max"],
        ipsae2_min=ipsae["ipsae2_min"],
        ipsae2_max=ipsae["ipsae2_max"],
        ipsae_d0dom_min=ipsae["ipsae_d0dom_min"],
        ipsae_d0dom_max=ipsae["ipsae_d0dom_max"],
        n_dom_residues=int(ipsae["n_dom_residues"]),
        min_pae=ipsae["min_pae"],
        mean_confident_pae=ipsae["mean_confident_pae"],
        lis=lis["lis"],
        n_lis_pairs=int(lis["n_lis_pairs"]),
        pdockq2_chain_a=pdockq2["pdockq2_chain_a"],
        pdockq2_chain_b=pdockq2["pdockq2_chain_b"],
        pdockq2_min=pdockq2["pdockq2_min"],
        pdockq2_max=pdockq2["pdockq2_max"],
        n_cb_contacts=int(pdockq2["n_cb_contacts"]),
        interface_plddt_a=pdockq2["interface_plddt_a"],
        interface_plddt_b=pdockq2["interface_plddt_b"],
        heavy_atom_contacts=int(geom["heavy_atom_contacts"]),
        steric_clashes=int(geom["steric_clashes"]),
        pocket_engagement_fraction=geom["pocket_engagement_fraction"],
        peptide_mean_plddt=geom["peptide_mean_plddt"],
        composite_rank_score=round(max(0.0, min(1.0, composite)), 5),
        is_synthetic=is_synthetic,
    )


def generate_calibrated_synthetic_af3_sample(
    job_name: str,
    sample_id: str,
    receptor_seq: str,
    peptide_seq: str,
    receptor_pocket_residues: Sequence[int],
    quality_level: float,
    reported_iptm: float | None = None,
    seed: int = 42,
) -> ParsedAF3Sample:
    """Create a synthetic AF3 sample fixture (`is_synthetic=True`) for unit testing & dry-run demos.

    Explicitly models how high quality yields tight inter-chain PAE along receptor pocket residues
    and docked peptide contacts, whereas decoy/non-binder quality produces high inter-chain PAE (> 20 A)
    and separated peptide coordinates.
    """
    rng = np.random.default_rng(seed)
    n_r = len(receptor_seq)
    n_p = len(peptide_seq)
    n_tot = n_r + n_p

    # Intra-receptor globular fold PAE + intra-peptide PAE
    pae = np.full((n_tot, n_tot), 24.0, dtype=float)
    pae[:n_r, :n_r] = rng.uniform(1.2, 4.5, size=(n_r, n_r))
    np.fill_diagonal(pae, 0.5)

    if quality_level >= 0.70:
        pep_intra = rng.uniform(0.7, 2.0, size=(n_p, n_p))
        inter_base = 0.72 + (0.95 - min(quality_level, 0.95)) * 5.0
    elif quality_level >= 0.50:
        pep_intra = rng.uniform(2.5, 6.0, size=(n_p, n_p))
        inter_base = 2.0 + (0.70 - quality_level) * 20.0
    else:
        pep_intra = rng.uniform(10.0, 20.0, size=(n_p, n_p))
        inter_base = rng.uniform(18.5, 29.0)
    pae[n_r:, n_r:] = pep_intra

    pocket_0 = [r - 1 for r in receptor_pocket_residues if 1 <= r <= n_r]
    for r_i in pocket_0:
        for p_j in range(n_r, n_tot):
            noise = rng.normal(0.0, 0.15 if quality_level >= 0.70 else 0.45)
            val = float(np.clip(inter_base + noise, 0.65, 31.75))
            pae[r_i, p_j] = val
            pae[p_j, r_i] = val + float(rng.uniform(0.0, 0.15))

    # Construct aligned mmCIF atoms: receptor pocket clustered around origin, peptide docked along cleft if quality>=0.45
    atoms: list[MmcifAtom] = []
    rec_plddt = float(np.clip(82.0 + 12.0 * quality_level, 65.0, 97.0))
    pep_plddt = float(np.clip(35.0 + 58.0 * quality_level, 32.0, 96.0))

    for r_idx in range(1, n_r + 1):
        in_pocket = r_idx in receptor_pocket_residues
        if in_pocket:
            p_pos = list(receptor_pocket_residues).index(r_idx)
            ca_xyz = np.array([1.2 * p_pos, 4.0 * math.sin(p_pos * 0.7), 0.0])
            cb_xyz = ca_xyz + np.array([0.0, 0.0, 1.5])
        else:
            ca_xyz = np.array([-15.0 - 0.3 * r_idx, 12.0, -8.0])
            cb_xyz = ca_xyz + np.array([0.0, 1.4, 0.0])
        res3 = "GLY" if receptor_seq[r_idx - 1] == "G" else "ALA"
        atoms.append(MmcifAtom("A", r_idx, res3, "CA", "C", float(ca_xyz[0]), float(ca_xyz[1]), float(ca_xyz[2]), rec_plddt))
        if res3 != "GLY":
            atoms.append(MmcifAtom("A", r_idx, res3, "CB", "C", float(cb_xyz[0]), float(cb_xyz[1]), float(cb_xyz[2]), rec_plddt))

    sep_offset = 0.0 if quality_level >= 0.5 else (16.0 - 20.0 * quality_level)
    for p_idx in range(1, n_p + 1):
        # Dock peptide along pocket axis (z ~ 4.8 A away from CB when active; far > 18 A when decoy)
        ca_xyz = np.array([1.2 * min(p_idx - 1, len(pocket_0) - 1), 2.5, 4.8 + sep_offset])
        cb_xyz = ca_xyz + np.array([0.0, 0.2, -1.3])
        res3 = "GLY" if peptide_seq[p_idx - 1] == "G" else "ALA"
        atoms.append(MmcifAtom("B", p_idx, res3, "CA", "C", float(ca_xyz[0]), float(ca_xyz[1]), float(ca_xyz[2]), pep_plddt))
        if res3 != "GLY":
            atoms.append(MmcifAtom("B", p_idx, res3, "CB", "C", float(cb_xyz[0]), float(cb_xyz[1]), float(cb_xyz[2]), pep_plddt))

    iptm_val = float(reported_iptm) if reported_iptm is not None else float(np.clip(0.28 + 0.62 * quality_level, 0.15, 0.94))
    ptm_val = float(np.clip(0.55 + 0.35 * quality_level, 0.40, 0.92))
    ranking = 0.8 * iptm_val + 0.2 * ptm_val + 0.5 * 0.08
    summary: dict[str, Any] = {
        "iptm": round(iptm_val, 4),
        "ptm": round(ptm_val, 4),
        "ranking_score": round(ranking, 4),
        "fraction_disordered": 0.08,
        "has_clash": False,
        "chain_ids": ["A", "B"],
        "chain_pair_iptm": [[ptm_val, iptm_val], [iptm_val, 0.03 if n_p < 20 else ptm_val]],
        "chain_pair_pae_min": [[0.9, float(np.min(pae[:n_r, n_r:]))], [float(np.min(pae[n_r:, :n_r])), 0.9]],
    }
    token_chain_ids = ["A"] * n_r + ["B"] * n_p
    return ParsedAF3Sample(
        job_name=job_name,
        sample_id=sample_id,
        summary=summary,
        pae=pae,
        token_chain_ids=token_chain_ids,
        atom_plddts=np.asarray([a.plddt for a in atoms], dtype=float),
        atom_chain_ids=[a.chain_id for a in atoms],
        atoms=atoms,
    )


def aggregate_sample_scores(records: Sequence[ComplexScoreRecord]) -> list[dict[str, object]]:
    """Aggregate per-seed/sample scores by job_name (mean, std, median, top1 by ipSAE_min)."""
    by_job: dict[str, list[ComplexScoreRecord]] = {}
    for rec in records:
        by_job.setdefault(rec.job_name, []).append(rec)

    aggregated: list[dict[str, object]] = []
    for job_name, recs in sorted(by_job.items()):
        top = max(recs, key=lambda r: (r.ipsae_min, r.af3_iptm, r.pdockq2_min))
        iptms = np.asarray([r.af3_iptm for r in recs], dtype=float)
        ipsaes = np.asarray([r.ipsae_min for r in recs], dtype=float)
        pdockq2s = np.asarray([r.pdockq2_min for r in recs], dtype=float)
        liss = np.asarray([r.lis for r in recs], dtype=float)
        composites = np.asarray([r.composite_rank_score for r in recs], dtype=float)
        aggregated.append(
            {
                "job_name": job_name,
                "n_models": len(recs),
                "top_sample_id": top.sample_id,
                "iptm_mean": round(float(np.mean(iptms)), 4),
                "iptm_std": round(float(np.std(iptms, ddof=1)) if len(recs) > 1 else 0.0, 4),
                "ipsae_min_mean": round(float(np.mean(ipsaes)), 4),
                "ipsae_min_std": round(float(np.std(ipsaes, ddof=1)) if len(recs) > 1 else 0.0, 4),
                "ipsae_min_top": top.ipsae_min,
                "pdockq2_min_mean": round(float(np.mean(pdockq2s)), 4),
                "lis_mean": round(float(np.mean(liss)), 4),
                "min_pae_best": round(float(min(r.min_pae for r in recs)), 3),
                "pocket_engagement_top": top.pocket_engagement_fraction,
                "composite_rank_score_mean": round(float(np.mean(composites)), 4),
                "composite_rank_score_top": top.composite_rank_score,
                "is_synthetic": any(r.is_synthetic for r in recs),
            }
        )
    return aggregated
