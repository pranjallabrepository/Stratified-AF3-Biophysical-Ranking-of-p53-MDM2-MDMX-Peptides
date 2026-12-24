# Scientific Critique & Methodological Upgrade Report

**Project Proposal Under Review:** *Can AI predict protein–protein interactions?* (ST4Health M1 Biology Advanced, 17/12/2026)  
**Target Checkpoint:** p53 transactivation domain 1 (`TP53`, UniProt `P04637`, residues 15–29) binding to `MDM2` (UniProt `Q00987`) and its structural paralog `MDMX/MDM4` (UniProt `O15151`).

---

## 1. Executive Appraisal of the Proposal

The original proposal poses a sharp, translationally relevant question:

> *"Can the structure-based AI model AlphaFold3 rank the binding strength of novel p53-derived peptide variants to MDM2 well enough to prioritise which ones are taken into wet-lab synthesis?"*

The strengths of the proposal are clear:
1. **Tight experimental loop**: pairing structure-based AI ranking with Surface Plasmon Resonance (`SPR`, $K_d$/$K_i$, $k_{\text{on}}, k_{\text{off}}$) via Spearman rank correlation ($\rho$) and downstream functional validation (`Co-IP`, Western blot for `p53`/`p21`, flow cytometry for `G0/G1`/`S`/`G2/M` arrest).
2. **Working pilot discrimination (Slide 9)**: Across 5 diffusion samples from 1 AF3 run, AF3 cleanly separated known strong nanomolar binder `PMI` (`ipTM = 0.844`) and native moderate binder `WT p53(15-29)` (`ipTM = 0.746`) from matched negative controls (`Scrambled = 0.352`, `3A mutant = 0.348`).

However, elevating the study from a coarse **binder-vs-scrambled classifier** into a rigorous, publishable **continuous affinity-ranking benchmark** requires addressing **seven critical biophysical, statistical, and computational flaws**:

---

## 2. Seven Critical Limitations & Direct Methodological Upgrades

### 2.1 `ipTM` Is Not a Binding Free Energy ($\Delta G_{\text{bind}}$) Surrogate
- **Problem:** AlphaFold 3 predicts a static structural placement confidence metric (`ipTM`), calibrated to reproduce crystallographic interface TM-scores across heterogeneous complexes, not equilibrium dissociation constants ($K_d = c^\circ e^{\Delta G_{\text{bind}}/RT}$) or off-rates ($k_{\text{off}}$).
- **Evidence:** Cia et al. (*FEBS Letters*, 2026) and Dunbrack (bioRxiv 2025/2026) show that global `ipTM` and structure-confidence metrics exhibit severe ceiling saturation near `0.75–0.90` among active binders and fail to distinguish single-point affinity mutants spanning $10^2\text{–}10^3\times$ changes in $K_d$. Furthermore, `google-deepmind/alphafold3/docs/output.md` explicitly warns that TM-score normalization suppresses `pTM < 0.05` when chains contain fewer than **20 tokens**, distorting global symmetric metrics on 12–15 aa peptides.
- **Upgrade Implemented:** Extract full token-level `pae`, per-atom `atom_plddts`, and 3D `mmCIF` coordinates to compute residue-pair **ipSAE** (`ipSAE_min`, `ipSAE_max`, `ipSAE_d0dom`), **ipSAE2** ($d_{0,\min}=2.0\text{ Å}$), **pDockQ2** ($L=1.31, x_0=84.733, k=0.075, b=0.005$), **LIS**, minimum cross-chain PAE (`min_PAE`), and directed receptor-to-peptide vs. peptide-to-receptor `chain_pair_iptm`, combined with explicit biophysical interface & conformational descriptors (`biophysics.py`).

### 2.2 Construct-Length Dilution vs. Autoinhibitory Lid Effects (`MDM2 17-125` vs `1-125` vs `1-491`)
- **Problem:** Modeling full-length `p53` (393 aa, containing extensive intrinsically disordered transactivation and C-terminal tails) and full-length `MDM2` (491 aa, containing an acidic central domain and RING finger) or comparing 15-mer peptides against 393-aa proteins injects hundreds of non-interacting low-pLDDT residues into global `ipTM`/`pTM` normalization.
- **Counter-effect to preserve:** Conversely, truncating too aggressively (`MDM2 25–109`, removing residues `1–24`) removes the dynamic **N-terminal autoinhibitory lid** (residues `16–24` / `1–24`) that partially occludes the cleft in apo-MDM2 and modulates peptide thermodynamics and kinetics (`-TΔS`; Pazgier et al.; Dastidar et al.).
- **Upgrade Implemented:** Every peptide candidate is standardized across **three matched receptor constructs**:
  1. `MDM2_core_17_125` (`109 aa`, canonical crystal construct `1YCR`, lid-truncated)
  2. `MDM2_lid_1_125` (`125 aa`, preserving the N-terminal autoinhibitory lid)
  3. `MDMX_core_15_129` (`115 aa`, structural paralog `MDM4` `O15151`, p53-binding cleft)
  Wait-time overhead on AF3 Server remains small (`~140` tokens/complex), while avoiding 491/393-aa disorder inflation.

### 2.3 Missing Paralog Axis: Co-Targeting `MDMX` (`MDM4`)
- **Problem:** As noted on Slide 16, focusing solely on `MDM2` overlooks `MDMX` (`MDM4`, `O15151`), which lacks intrinsic E3 ligase activity yet stabilizes MDM2 via RING heterodimerization and directly sequesters the `p53` transactivation domain. Tumors overexpressing `MDMX` resist MDM2-selective antagonists (such as Nutlin-3a, $>40\times$ weaker against `MDMX`), because of four non-conserved pocket substitutions (`L54M`, `F86L`, `H96P`, `I99L` in MDM2 → MDMX numbering `Met53, Leu85, Pro95, Leu98`).
- **Upgrade Implemented:** Dual-panel AF3 batch generation and dual-target SPR profiling against both `MDM2` and `MDMX`, flagging residues at position 6 (`L22 -> Y` cation-π with `K94/K93`) and C-terminal positions 10–12 (`P27` replacement, `S11/P12` cleft engagement near `MDM2 H96/Y100` vs `MDMX P95/Y99`).

### 2.4 Range-Restriction & Selection Bias When Choosing Candidates for Synthesis
- **Problem (Slide 15 acknowledgment):** If only top `ipTM` variants (`ipTM > 0.80`) are selected for solid-phase peptide synthesis and SPR, the measured affinity distribution suffers **range restriction** (`Var(ipTM) -> 0`). With $n = 8\text{–}10$ tightly clustered top candidates, sampling variance and a few ~2–3-fold affinity inversions collapse Spearman's $\rho$ (often below 0.3 or statistically indistinguishable from zero), creating a false negative—or conversely, validating only `PMI` + `WT` + `3A` artificially inflates $\rho \approx 1.0$ across bimodal extremes!
- **Upgrade Implemented:** `spr_evaluation.py` enforces **stratified candidate selection** across four bins (`High` > 0.80, `Medium` 0.65–0.80, `Gray-Zone/Weak` 0.45–0.65, plus `WT p53`, `PMI`, `pDI`, `Scrambled`, and `3A` controls; recommended minimum $N \ge 20\text{–}24$ variants at $\ge 80\%$ power to detect $|\rho| \ge 0.60$ at $\alpha = 0.05$). Our range-restriction simulator quantifies exact Spearman $\rho$ shrinkage under top-k truncation.

### 2.5 Uncoupled Intrinsic Disorder, Helicity Pre-Organization, and Chemical Modality Limits
- **Problem:** Free linear `p53(15-29)` is intrinsically disordered in aqueous solution and pays a large conformational entropy penalty ($-T\Delta S$) upon folding into an amphipathic $\alpha$-helix inside MDM2 (`P27` truncates C-terminal helicity in WT p53). Structure predictors evaluate the bound complex pose and under-weight unbound-state helicity unless sequence-level helix-propensity (`P27A`/`S`/`L` substitutions) is modeled.
- **AF3 Server Modality Constraint:** Standard AlphaFold Server (`dialect: "alphafoldserver"`) only accepts 20 canonical L-amino acids plus selected PTMs (`phosphorylation` etc.)—it **cannot** directly parameterize hydrocarbon staples (`i, i+7` `R8`/`S5` olefinic staples as in `ATSP-7041` and `ALRN-6924`), D-amino-acid retro-inverso scaffolds (`D-PMI-α/δ`), or lactam bridges without local open-source AF3 custom `userCCD` CIF definitions.
- **Upgrade Implemented:**
  - Separate **linear canonical-sequence variants** (e.g., `PMI`, `pDI`, `pDIQ`, `WT p53` P27 replacements, solubility/helical flanking optimization suitable for standard AF3 Server + genetically encodable mini-proteins/mRNA or cell-penetrating fusion tags) from **proteolytically stabilized peptidomimetic derivatives** (`Tat/Arg9/Penetratin` CPP-conjugated variants or downstream `i, i+7` stapling candidates requiring local AF3 `userCCD` / physics MD verification).

### 2.6 Single-Seed Stochastic Variance in AF3 Diffusion Sampling
- **Problem:** Slide 9 shows 5 diffusion samples from a single seed (`1 run`), where noisymsa/diffusion trajectories can shift ambiguous binders by `±0.08` `ipTM`.
- **Upgrade Implemented:** Export paired AF3 Server JSON batches using **5 distinct random seeds** (`5 seeds × 5 samples = 25 structures per complex`), aggregate mean, median, top-1 by `ipSAE_min`, inter-seed IQR, and **RMSF / triad pocket stability** across diffusion samples.

### 2.7 Cellular Translation Gaps (Impermeability, `TP53` Genotype, Overexpression Artifacts)
- **Problem:** Linear 12–15 aa peptides exhibit poor passive membrane permeability and rapid proteolytic degradation in serum, and p53 reactivation is mechanistically inactive in ~50% of human cancers carrying loss-of-function/missense `TP53` mutations. Overexpression Co-IP/luciferase reporters can also mask physiological stoichiometry.
- **Upgrade Implemented:** Pair-matched cellular validation using endogenous-level isogenic WT vs. `TP53-/-` / `R175H` cell pairs (`HCT116 TP53+/+` vs. `HCT116 TP53-/-`, `SJSA-1` [MDM2-amplified WT p53], `MCF-7` / `JEG-3` [MDMX-elevated WT p53]), coupled with a small-molecule positive control (`Nutlin-3a` / `Idasanutlin`) and CPP-tagged or lipid-nanoparticle / electroporation delivery controls with endogenous `MDM2`/`p21`/`PUMA` readouts and cleaved PARP/caspase-3 apoptosis kinetics.
