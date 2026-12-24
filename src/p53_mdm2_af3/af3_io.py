"""AlphaFold Server & local AF3 JSON job builders, mmCIF parser, and AF3 ZIP/directory output reader."""

from __future__ import annotations

import json
import re
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Final, Sequence

import numpy as np

from .sequences import ReceptorConstruct, validate_canonical_sequence

MAX_SERVER_JOBS_PER_FILE: Final[int] = 30
MAX_SERVER_TOKENS_PER_JOB: Final[int] = 5000


def sanitize_af3_name(name: str) -> str:
    """Replicate AlphaFold 3 job-name sanitization (alphanumeric, ., -, _)."""
    spaceless = name.strip().replace(" ", "_")
    return "".join(ch for ch in spaceless if ch.isalnum() or ch in "_-.")


def build_alphafoldserver_job(
    job_name: str,
    receptor_seq: str,
    peptide_seq: str,
    model_seeds: Sequence[int] | None = None,
    use_structure_template: bool = True,
) -> dict[str, Any]:
    """Construct one AlphaFold Server (`dialect='alphafoldserver'`, `version=1`) fold job.

    Chain order follows reverse spreadsheet ID assignment during translation:
    Chain A -> receptor_seq, Chain B -> peptide_seq.
    """
    r_seq = validate_canonical_sequence(receptor_seq)
    p_seq = validate_canonical_sequence(peptide_seq)
    total_tokens = len(r_seq) + len(p_seq)
    if total_tokens > MAX_SERVER_TOKENS_PER_JOB:
        raise ValueError(
            f"Job '{job_name}' has {total_tokens} tokens, exceeding AF Server limit {MAX_SERVER_TOKENS_PER_JOB}."
        )
    if not sanitize_af3_name(job_name):
        raise ValueError(f"Invalid AF3 job name: '{job_name}'")
    return {
        "name": job_name,
        "modelSeeds": list(model_seeds) if model_seeds is not None else [],
        "sequences": [
            {
                "proteinChain": {
                    "sequence": r_seq,
                    "count": 1,
                    "useStructureTemplate": bool(use_structure_template),
                }
            },
            {
                "proteinChain": {
                    "sequence": p_seq,
                    "count": 1,
                    "useStructureTemplate": bool(use_structure_template),
                }
            },
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    }


def build_alphafold3_local_job(
    job_name: str,
    receptor_seq: str,
    peptide_seq: str,
    model_seeds: Sequence[int] = (101, 202, 303, 404, 505),
    receptor_id: str = "A",
    peptide_id: str = "B",
    receptor_description: str | None = None,
    peptide_description: str | None = None,
    template_free: bool = False,
) -> dict[str, Any]:
    """Construct an open-source AlphaFold 3 (`dialect='alphafold3'`, `version=4`) input dict."""
    if not model_seeds:
        raise ValueError("Local alphafold3 JSON format requires at least one integer modelSeed.")
    r_entry: dict[str, Any] = {
        "id": receptor_id,
        "sequence": validate_canonical_sequence(receptor_seq),
    }
    p_entry: dict[str, Any] = {
        "id": peptide_id,
        "sequence": validate_canonical_sequence(peptide_seq),
    }
    if receptor_description:
        r_entry["description"] = receptor_description
    if peptide_description:
        p_entry["description"] = peptide_description
    if template_free:
        r_entry["templates"] = []
        p_entry["templates"] = []
    return {
        "name": job_name,
        "modelSeeds": list(model_seeds),
        "sequences": [{"protein": r_entry}, {"protein": p_entry}],
        "dialect": "alphafold3",
        "version": 4,
    }


def validate_alphafoldserver_batch(batch: Sequence[dict[str, Any]]) -> None:
    """Validate an AlphaFold Server batch JSON list against official constraints."""
    if not isinstance(batch, (list, tuple)) or len(batch) == 0:
        raise ValueError("AlphaFold Server JSON must be a non-empty list of fold jobs.")
    if len(batch) > MAX_SERVER_JOBS_PER_FILE:
        raise ValueError(
            f"Batch contains {len(batch)} jobs; AlphaFold Server daily batch limit is {MAX_SERVER_JOBS_PER_FILE}."
        )
    allowed_job_keys = {"name", "modelSeeds", "sequences", "dialect", "version"}
    allowed_protein_keys = {
        "sequence", "glycans", "modifications", "count", "useStructureTemplate", "maxTemplateDate"
    }
    for idx, job in enumerate(batch):
        extra = set(job.keys()) - allowed_job_keys
        if extra:
            raise ValueError(f"Job {idx} contains unexpected keys: {sorted(extra)}")
        if job.get("dialect") != "alphafoldserver" or job.get("version") != 1:
            raise ValueError(f"Job {idx} must set dialect='alphafoldserver' and version=1.")
        if not sanitize_af3_name(str(job.get("name", ""))):
            raise ValueError(f"Job {idx} has empty or invalid sanitized name.")
        tokens = 0
        for entity in job.get("sequences", []):
            if "proteinChain" not in entity:
                continue
            pc = entity["proteinChain"]
            extra_pc = set(pc.keys()) - allowed_protein_keys
            if extra_pc:
                raise ValueError(f"Job {idx} proteinChain has unexpected keys: {sorted(extra_pc)}")
            seq = validate_canonical_sequence(pc["sequence"])
            count = int(pc.get("count", 1))
            if count < 1:
                raise ValueError(f"Job {idx} count must be >= 1.")
            tokens += len(seq) * count
        if tokens > MAX_SERVER_TOKENS_PER_JOB:
            raise ValueError(f"Job {idx} exceeds 5000 tokens ({tokens}).")


def export_alphafoldserver_batches(
    receptors: Sequence[ReceptorConstruct],
    peptides: Sequence[tuple[str, str]],  # (peptide_id, sequence)
    out_dir: Path,
    prefix: str = "af3_server_batch",
    jobs_per_file: int = MAX_SERVER_JOBS_PER_FILE,
    model_seeds: Sequence[int] | None = None,
    use_structure_template: bool = True,
) -> list[Path]:
    """Generate chunked, ready-to-upload AlphaFold Server JSON files and a job manifest."""
    if not 1 <= jobs_per_file <= MAX_SERVER_JOBS_PER_FILE:
        raise ValueError(f"jobs_per_file must be between 1 and {MAX_SERVER_JOBS_PER_FILE}.")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    all_jobs: list[dict[str, Any]] = []
    manifest_rows: list[dict[str, object]] = []
    for receptor in receptors:
        for pep_id, pep_seq in peptides:
            job_name = f"{receptor.construct_id}__{pep_id}"
            job = build_alphafoldserver_job(
                job_name=job_name,
                receptor_seq=receptor.sequence,
                peptide_seq=pep_seq,
                model_seeds=model_seeds,
                use_structure_template=use_structure_template,
            )
            all_jobs.append(job)
            manifest_rows.append(
                {
                    "job_name": job_name,
                    "sanitized_name": sanitize_af3_name(job_name),
                    "receptor_id": receptor.construct_id,
                    "receptor_len": len(receptor.sequence),
                    "peptide_id": pep_id,
                    "peptide_seq": pep_seq,
                    "peptide_len": len(pep_seq),
                    "total_tokens": len(receptor.sequence) + len(pep_seq),
                }
            )

    written: list[Path] = []
    for chunk_idx in range(0, len(all_jobs), jobs_per_file):
        chunk = all_jobs[chunk_idx : chunk_idx + jobs_per_file]
        validate_alphafoldserver_batch(chunk)
        batch_num = chunk_idx // jobs_per_file + 1
        out_path = out_dir / f"{prefix}_{batch_num:02d}.json"
        out_path.write_text(json.dumps(chunk, indent=2) + "\n", encoding="utf-8")
        written.append(out_path)

    manifest_path = out_dir / f"{prefix}_manifest.json"
    manifest_path.write_text(json.dumps(manifest_rows, indent=2) + "\n", encoding="utf-8")
    written.append(manifest_path)
    return written


@dataclass(frozen=True)
class MmcifAtom:
    """Minimal atomic record parsed from an AlphaFold 3 mmCIF coordinate file."""

    chain_id: str
    res_id: int
    res_name: str
    atom_name: str
    element: str
    x: float
    y: float
    z: float
    plddt: float


def _tokenize_cif_row(line: str) -> list[str]:
    """Split a CIF data row respecting single/double quoted strings."""
    tokens: list[str] = []
    i, n = 0, len(line)
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n:
            break
        if line[i] in ("'", '"'):
            quote = line[i]
            i += 1
            start = i
            while i < n and not (line[i] == quote and (i + 1 == n or line[i + 1].isspace())):
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and not line[i].isspace():
                i += 1
            tokens.append(line[start:i])
    return tokens


def parse_mmcif_atoms(mmcif_text: str) -> list[MmcifAtom]:
    """Parse `_atom_site` records from an AlphaFold 3 mmCIF text string."""
    lines = mmcif_text.splitlines()
    n = len(lines)
    i = 0
    atoms: list[MmcifAtom] = []

    while i < n:
        stripped = lines[i].strip()
        if stripped == "loop_":
            i += 1
            headers: list[str] = []
            while i < n and lines[i].strip().startswith("_"):
                headers.append(lines[i].strip())
                i += 1
            if headers and headers[0].startswith("_atom_site."):
                col_idx = {h: idx for idx, h in enumerate(headers)}
                chain_col = (
                    col_idx.get("_atom_site.label_asym_id")
                    if "_atom_site.label_asym_id" in col_idx
                    else col_idx.get("_atom_site.auth_asym_id")
                )
                res_col = (
                    col_idx.get("_atom_site.label_seq_id")
                    if "_atom_site.label_seq_id" in col_idx
                    else col_idx.get("_atom_site.auth_seq_id")
                )
                comp_col = col_idx.get("_atom_site.label_comp_id", col_idx.get("_atom_site.auth_comp_id"))
                atom_col = col_idx.get("_atom_site.label_atom_id", col_idx.get("_atom_site.auth_atom_id"))
                elem_col = col_idx.get("_atom_site.type_symbol")
                x_col = col_idx.get("_atom_site.Cartn_x")
                y_col = col_idx.get("_atom_site.Cartn_y")
                z_col = col_idx.get("_atom_site.Cartn_z")
                b_col = col_idx.get("_atom_site.B_iso_or_equiv")
                group_col = col_idx.get("_atom_site.group_PDB")

                if None in (chain_col, res_col, comp_col, atom_col, x_col, y_col, z_col):
                    raise ValueError("mmCIF _atom_site loop is missing mandatory coordinate columns.")

                while i < n:
                    row_str = lines[i].strip()
                    if not row_str or row_str.startswith("#") or row_str == "loop_" or row_str.startswith("_"):
                        break
                    fields = _tokenize_cif_row(row_str)
                    if len(fields) < len(headers):
                        break
                    group_pdb = fields[group_col] if group_col is not None else "ATOM"
                    if group_pdb in ("ATOM", "HETATM"):
                        res_raw = fields[res_col]  # type: ignore[index]
                        res_id = int(res_raw) if res_raw not in (".", "?") else 0
                        atom_name = fields[atom_col]  # type: ignore[index]
                        elem = fields[elem_col] if elem_col is not None else atom_name[0]
                        plddt_val = float(fields[b_col]) if (b_col is not None and fields[b_col] not in (".", "?")) else 0.0
                        atoms.append(
                            MmcifAtom(
                                chain_id=fields[chain_col],  # type: ignore[index]
                                res_id=res_id,
                                res_name=fields[comp_col],  # type: ignore[index]
                                atom_name=atom_name,
                                element=elem,
                                x=float(fields[x_col]),  # type: ignore[index]
                                y=float(fields[y_col]),  # type: ignore[index]
                                z=float(fields[z_col]),  # type: ignore[index]
                                plddt=plddt_val,
                            )
                        )
                    i += 1
                break
        i += 1
    return atoms


@dataclass
class ParsedAF3Sample:
    """In-memory representation of a single AlphaFold 3 predicted complex sample."""

    job_name: str
    sample_id: str
    summary: dict[str, Any]
    pae: np.ndarray
    token_chain_ids: list[str]
    atom_plddts: np.ndarray | None
    atom_chain_ids: list[str] | None
    atoms: list[MmcifAtom]


_SERVER_IDX_PATTERN: Final[re.Pattern[str]] = re.compile(r"^(.*)_summary_confidences_(\d+)\.json$")
_OPEN_SUMMARY_PATTERN: Final[re.Pattern[str]] = re.compile(r"^(.*)_summary_confidences\.json$")


def _discover_sample_groups(names: Sequence[str]) -> list[tuple[str, str, str | None, str | None, str | None]]:
    """Pair summary_confidences, full_data/confidences, and mmCIF paths across AF3 Server & CLI layouts."""
    name_set = set(names)
    groups: list[tuple[str, str, str | None, str | None, str | None]] = []

    for fname in sorted(names):
        if fname.endswith("_summary_confidences.json") or re.search(r"_summary_confidences_\d+\.json$", fname):
            m_srv = _SERVER_IDX_PATTERN.match(fname)
            if m_srv:
                stem, idx = m_srv.group(1), m_srv.group(2)
                full_cand = f"{stem}_full_data_{idx}.json"
                conf_cand = full_cand if full_cand in name_set else (
                    f"{stem}_confidences_{idx}.json" if f"{stem}_confidences_{idx}.json" in name_set else None
                )
                cif_cand = f"{stem}_model_{idx}.cif" if f"{stem}_model_{idx}.cif" in name_set else None
                job_name = Path(stem).name.removeprefix("fold_")
                sample_id = f"model_{idx}"
                groups.append((job_name, sample_id, fname, conf_cand, cif_cand))
            else:
                m_open = _OPEN_SUMMARY_PATTERN.match(fname)
                if m_open:
                    stem = m_open.group(1)
                    conf_cand = f"{stem}_confidences.json" if f"{stem}_confidences.json" in name_set else (
                        f"{stem}_full_data.json" if f"{stem}_full_data.json" in name_set else None
                    )
                    cif_cand = f"{stem}_model.cif" if f"{stem}_model.cif" in name_set else None
                    parent_name = Path(fname).parent.name
                    sample_id = parent_name if "seed-" in parent_name else "top_ranked"
                    job_name = Path(stem).name
                    if "seed-" in sample_id and f"_{sample_id}" in job_name:
                        job_name = job_name.replace(f"_{sample_id}", "")
                    groups.append((job_name, sample_id, fname, conf_cand, cif_cand))
    return groups


def _build_parsed_sample(
    job_name: str,
    sample_id: str,
    summary_raw: str,
    conf_raw: str | None,
    cif_raw: str | None,
) -> ParsedAF3Sample:
    summary = json.loads(summary_raw)
    if conf_raw is not None:
        conf = json.loads(conf_raw)
        pae = np.asarray(conf["pae"], dtype=float)
        token_chain_ids = [str(c) for c in conf["token_chain_ids"]]
        atom_plddts = (
            np.asarray(conf["atom_plddts"], dtype=float)
            if "atom_plddts" in conf and conf["atom_plddts"] is not None
            else None
        )
        atom_chain_ids = (
            [str(c) for c in conf["atom_chain_ids"]]
            if "atom_chain_ids" in conf and conf["atom_chain_ids"] is not None
            else None
        )
    else:
        pae = np.zeros((0, 0), dtype=float)
        token_chain_ids = []
        atom_plddts = None
        atom_chain_ids = None

    atoms = parse_mmcif_atoms(cif_raw) if cif_raw is not None else []
    return ParsedAF3Sample(
        job_name=job_name,
        sample_id=sample_id,
        summary=summary,
        pae=pae,
        token_chain_ids=token_chain_ids,
        atom_plddts=atom_plddts,
        atom_chain_ids=atom_chain_ids,
        atoms=atoms,
    )


def load_af3_samples_from_zip(zip_path: Path) -> list[ParsedAF3Sample]:
    """Load all predicted sample triples (`summary`, `confidences`/`full_data`, `.cif`) from an AF3 ZIP."""
    zip_path = Path(zip_path)
    samples: list[ParsedAF3Sample] = []
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = [info.filename for info in zf.infolist() if not info.is_dir()]
        for job_name, sample_id, sum_f, conf_f, cif_f in _discover_sample_groups(names):
            sum_txt = zf.read(sum_f).decode("utf-8") if sum_f else "{}"
            conf_txt = zf.read(conf_f).decode("utf-8") if conf_f else None
            cif_txt = zf.read(cif_f).decode("utf-8") if cif_f else None
            # Prefer ZIP filename stem if sample job_name is generic
            resolved_job = job_name if job_name else zip_path.stem
            samples.append(_build_parsed_sample(resolved_job, sample_id, sum_txt, conf_txt, cif_txt))
    return samples


def load_af3_samples_from_directory(root_dir: Path) -> list[ParsedAF3Sample]:
    """Load AF3 samples recursively from an extracted directory tree or ZIP files inside it."""
    root_dir = Path(root_dir)
    samples: list[ParsedAF3Sample] = []
    for zpath in sorted(root_dir.glob("*.zip")):
        samples.extend(load_af3_samples_from_zip(zpath))

    rel_files = [
        p.relative_to(root_dir).as_posix()
        for p in root_dir.rglob("*")
        if p.is_file() and p.suffix in {".json", ".cif"}
    ]
    for job_name, sample_id, sum_f, conf_f, cif_f in _discover_sample_groups(rel_files):
        sum_txt = (root_dir / sum_f).read_text(encoding="utf-8") if sum_f else "{}"
        conf_txt = (root_dir / conf_f).read_text(encoding="utf-8") if conf_f else None
        cif_txt = (root_dir / cif_f).read_text(encoding="utf-8") if cif_f else None
        samples.append(_build_parsed_sample(job_name, sample_id, sum_txt, conf_txt, cif_txt))
    return samples
