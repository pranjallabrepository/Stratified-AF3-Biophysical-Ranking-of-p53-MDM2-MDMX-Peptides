"""Verified human canonical protein sequences, receptor constructs, binding pockets, and literature peptide benchmarks."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Final

# UniProt P04637 (P53_HUMAN, 393 aa) - verified canonical sequence
TP53_P04637: Final[str] = (
    "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP"
    "DEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAK"
    "SVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHE"
    "RCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNS"
    "SCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELP"
    "PGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPG"
    "GSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSD"
)

# UniProt Q00987 (MDM2_HUMAN, 491 aa) - verified canonical sequence
MDM2_Q00987: Final[str] = (
    "MCNTNMSVPTDGAVTTSQIPASEQETLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQY"
    "IMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVVVNQQESSDSGT"
    "SVSENRCHLEGGSDQKDLVQELQEEKPSSSHLVSRPSTSSRRRAISETEENSDELSGERQ"
    "RKRHKSDSISLSFDESLALCVIREICCERSSSSESTGTPSNPDLDAGVSEHSGDWLDQDS"
    "VSDQFSVEFEVESLDSEDYSLSEEGQELSDEDDEVYQVTVYQAGESDTDSFEEDPEISLA"
    "DYWKCTSCNEMNPPLPSHCNRCWALRENWLPEDKGKDKGEISEKAKLENSTQAEEGFDVP"
    "DCKKTIVNDSRESCVEENDDKITQASQSQESEDYSQPSTSSSIIYSSQEDVKEFEREETQ"
    "DKEESVESSLPLNAIEPCVICQGRPKNGCIVHGKTGHLMACFTCAKKLKKRNKPCPVCRQ"
    "PIQMIVLTYFP"
)

# UniProt O15151 (MDM4_HUMAN / MDMX, 490 aa) - verified canonical sequence (RefSeq NP_002384.2)
MDMX_O15151: Final[str] = (
    "MTSFSTSAQCSTSDSACRISPGQINQVRPKLPLLKILHAAGAQGEMFTVKEVMHYLGQYI"
    "MVKQLYDQQEQHMVYCGGDLLGELLGRQSFSVKDPSPLYDMLRKNLVTLATATTDAAQTL"
    "ALAQDHSMDIPSQDQLKQSAEESSTSRKRTTEDDIPTLPTSEHKCIHSREDEDLIENLAQ"
    "DETSRLDLGFEEWDVAGLPWWFLGNLRSNYTPRSNGSTDLQTNQDVGTAIVSDTTDDLWF"
    "LNESVSEQLGVGIKVEAADTEQTSEEVGKVSDKKVIEVGKNDDLEDSKSLSDDTDVEVTS"
    "EDEWQCTECKKFNSPSKRYCFRCWALRKDWYSDCSKLTHSLSTSDITAIPEKENEGNDVP"
    "DCRRTISAPVVRPKDAYIKKENSKLFDPCNSVEFLDLAHSSESQETISSMGEQLDNLSEQ"
    "RTDTENMEDCQNLLKPCSLCEKRPRDGNIIHGRTGHLVTCFHCARRLKKAGASCPICKK"
    "EIQLVIKVFIA"
)

STANDARD_AA: Final[frozenset[str]] = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Sequence length and motif integrity checks on module import
assert len(TP53_P04637) == 393, f"Expected TP53 length 393, got {len(TP53_P04637)}"
assert TP53_P04637[14:29] == "SQETFSDLWKLLPEN", "TP53 15-29 TAD1 slice mismatch"
assert len(MDM2_Q00987) == 491, f"Expected MDM2 length 491, got {len(MDM2_Q00987)}"
assert len(MDMX_O15151) == 490, f"Expected MDMX length 490, got {len(MDMX_O15151)}"

# Canonical 14 hydrophobic pocket residues in full-length 1-based numbering
# References: Kussie et al. (Science 1996, 1YCR); Popowicz et al. / Gollner et al. PMC4838565
MDM2_POCKET_RESIDUES_1BASE: Final[tuple[int, ...]] = (
    54, 57, 61, 62, 67, 72, 75, 86, 91, 93, 96, 99, 100, 101
)
MDMX_POCKET_RESIDUES_1BASE: Final[tuple[int, ...]] = (
    53, 56, 60, 61, 66, 71, 74, 85, 90, 92, 95, 98, 99, 100
)


@dataclass(frozen=True)
class ReceptorConstruct:
    """Definition of a receptor protein or binding-domain construct."""

    construct_id: str
    gene: str
    uniprot_id: str
    start_res: int  # 1-based inclusive
    end_res: int    # 1-based inclusive
    sequence: str
    includes_lid: bool
    description: str
    pocket_residues_local_1base: tuple[int, ...]


def _map_pocket_residues(
    full_pocket: tuple[int, ...], start_res: int, end_res: int
) -> tuple[int, ...]:
    return tuple(r - start_res + 1 for r in full_pocket if start_res <= r <= end_res)


RECEPTOR_CONSTRUCTS: Final[dict[str, ReceptorConstruct]] = {
    "MDM2_core_17_125": ReceptorConstruct(
        construct_id="MDM2_core_17_125",
        gene="MDM2",
        uniprot_id="Q00987",
        start_res=17,
        end_res=125,
        sequence=MDM2_Q00987[16:125],
        includes_lid=False,
        description="Canonical 1YCR N-terminal p53-binding domain (residues 17-125, 109 aa)",
        pocket_residues_local_1base=_map_pocket_residues(MDM2_POCKET_RESIDUES_1BASE, 17, 125),
    ),
    "MDM2_lid_1_125": ReceptorConstruct(
        construct_id="MDM2_lid_1_125",
        gene="MDM2",
        uniprot_id="Q00987",
        start_res=1,
        end_res=125,
        sequence=MDM2_Q00987[0:125],
        includes_lid=True,
        description="MDM2 N-terminal p53-binding domain including autoinhibitory lid (residues 1-125, 125 aa)",
        pocket_residues_local_1base=_map_pocket_residues(MDM2_POCKET_RESIDUES_1BASE, 1, 125),
    ),
    "MDM2_core_25_109": ReceptorConstruct(
        construct_id="MDM2_core_25_109",
        gene="MDM2",
        uniprot_id="Q00987",
        start_res=25,
        end_res=109,
        sequence=MDM2_Q00987[24:109],
        includes_lid=False,
        description="Minimal crystallizable MDM2 core cleft without flexible N/C flanking tails (residues 25-109, 85 aa)",
        pocket_residues_local_1base=_map_pocket_residues(MDM2_POCKET_RESIDUES_1BASE, 25, 109),
    ),
    "MDM2_full": ReceptorConstruct(
        construct_id="MDM2_full",
        gene="MDM2",
        uniprot_id="Q00987",
        start_res=1,
        end_res=491,
        sequence=MDM2_Q00987,
        includes_lid=True,
        description="Full-length human MDM2 (residues 1-491, 491 aa; for construct-dilution comparison)",
        pocket_residues_local_1base=_map_pocket_residues(MDM2_POCKET_RESIDUES_1BASE, 1, 491),
    ),
    "MDMX_core_15_129": ReceptorConstruct(
        construct_id="MDMX_core_15_129",
        gene="MDM4",
        uniprot_id="O15151",
        start_res=15,
        end_res=129,
        sequence=MDMX_O15151[14:129],
        includes_lid=False,
        description="Human MDMX/MDM4 N-terminal p53-binding domain (residues 15-129, 115 aa)",
        pocket_residues_local_1base=_map_pocket_residues(MDMX_POCKET_RESIDUES_1BASE, 15, 129),
    ),
    "MDMX_core_23_111": ReceptorConstruct(
        construct_id="MDMX_core_23_111",
        gene="MDM4",
        uniprot_id="O15151",
        start_res=23,
        end_res=111,
        sequence=MDMX_O15151[22:111],
        includes_lid=False,
        description="Minimal human MDMX crystal domain (residues 23-111, 89 aa; cf. Popowicz et al.)",
        pocket_residues_local_1base=_map_pocket_residues(MDMX_POCKET_RESIDUES_1BASE, 23, 111),
    ),
    "MDMX_full": ReceptorConstruct(
        construct_id="MDMX_full",
        gene="MDM4",
        uniprot_id="O15151",
        start_res=1,
        end_res=490,
        sequence=MDMX_O15151,
        includes_lid=False,
        description="Full-length human MDMX/MDM4 (residues 1-490, 490 aa)",
        pocket_residues_local_1base=_map_pocket_residues(MDMX_POCKET_RESIDUES_1BASE, 1, 490),
    ),
}


def get_receptor_construct(construct_id: str) -> ReceptorConstruct:
    """Return a validated receptor construct definition by ID."""
    if construct_id not in RECEPTOR_CONSTRUCTS:
        valid = ", ".join(sorted(RECEPTOR_CONSTRUCTS))
        raise KeyError(f"Unknown receptor construct '{construct_id}'. Valid choices: {valid}")
    return RECEPTOR_CONSTRUCTS[construct_id]


@dataclass(frozen=True)
class BenchmarkPeptide:
    """Literature & proposal-slide peptide benchmark record."""

    peptide_id: str
    sequence: str
    role: str
    mdm2_kd_nm: float | None
    mdmx_kd_nm: float | None
    assay_type: str
    slide9_iptm_mean: float | None
    source: str


# Note on negative controls:
# - p53_3A_mutant sequence SQETASDLAKLAPEN matches F19A/W23A/L26A triad ablation (Kashima et al., Anal Chem 2017)
# - Scrambled_p53_control matches the exact composition of WT p53(15-29) (SQETFSDLWKLLPEN) with triad spacing destroyed
BENCHMARK_PEPTIDES: Final[dict[str, BenchmarkPeptide]] = {
    "PMI": BenchmarkPeptide(
        peptide_id="PMI",
        sequence="TSFAEYWNLLSP",
        role="Anchor_Strong",
        mdm2_kd_nm=3.4,
        mdmx_kd_nm=4.2,
        assay_type="SPR competition",
        slide9_iptm_mean=0.844,
        source="Pazgier et al., PNAS 2009 (PDB 3EQS/3EQY); Proposal Slide 9",
    ),
    "pDI": BenchmarkPeptide(
        peptide_id="pDI",
        sequence="LTFEHYWAQLTS",
        role="Anchor_Strong",
        mdm2_kd_nm=3.6,
        mdmx_kd_nm=6.1,
        assay_type="Fluorescence polarization",
        slide9_iptm_mean=None,
        source="Phan et al., J Biol Chem 2010 (PDB 3FDO/3G03)",
    ),
    "pDIQ": BenchmarkPeptide(
        peptide_id="pDIQ",
        sequence="ETFEHWWSQLLS",
        role="Anchor_Strong",
        mdm2_kd_nm=8.0,
        mdmx_kd_nm=110.0,
        assay_type="IC50 literature panel",
        slide9_iptm_mean=None,
        source="Rasafar et al. 2020 (PMC7351717; PDB 3JZR)",
    ),
    "WT_p53_15_29": BenchmarkPeptide(
        peptide_id="WT_p53_15_29",
        sequence="SQETFSDLWKLLPEN",
        role="Anchor_Moderate",
        mdm2_kd_nm=140.0,
        mdmx_kd_nm=270.0,
        assay_type="SPR competition",
        slide9_iptm_mean=0.746,
        source="Pazgier et al., PNAS 2009; Kussie et al., Science 1996 (PDB 1YCR); Proposal Slide 8-9",
    ),
    "WT_p53_17_28": BenchmarkPeptide(
        peptide_id="WT_p53_17_28",
        sequence="ETFSDLWKLLPE",
        role="Anchor_Moderate",
        mdm2_kd_nm=460.0,
        mdmx_kd_nm=655.0,
        assay_type="SPR competition (fold-change vs PMI)",
        slide9_iptm_mean=None,
        source="Pazgier et al., PNAS 2009 (135x weaker on MDM2, 156x weaker on MDMX vs PMI)",
    ),
    "p53_3A_mutant": BenchmarkPeptide(
        peptide_id="p53_3A_mutant",
        sequence="SQETASDLAKLAPEN",
        role="Control_Negative",
        mdm2_kd_nm=None,
        mdmx_kd_nm=None,
        assay_type="Non-binder triple Ala F19A/W23A/L26A control",
        slide9_iptm_mean=0.348,
        source="Proposal Slide 9; Kashima et al., Anal Chem 2017",
    ),
    "Scrambled_p53_control": BenchmarkPeptide(
        peptide_id="Scrambled_p53_control",
        sequence="WLFTLSPDQESLEKN",
        role="Control_Negative",
        mdm2_kd_nm=None,
        mdmx_kd_nm=None,
        assay_type="Composition-matched scrambled sequence control",
        slide9_iptm_mean=0.352,
        source="Proposal Slide 9 composition match (F/W/L spacing disrupted)",
    ),
}


def validate_canonical_sequence(seq: str) -> str:
    """Validate that a sequence uses only the 20 standard uppercase amino acids allowed by AF3 Server."""
    cleaned = seq.strip().upper()
    if not cleaned:
        raise ValueError("Sequence cannot be empty.")
    invalid = set(cleaned) - STANDARD_AA
    if invalid:
        raise ValueError(
            f"Sequence '{cleaned}' contains non-canonical residue symbols forbidden by AlphaFold Server: "
            f"{sorted(invalid)}"
        )
    return cleaned
