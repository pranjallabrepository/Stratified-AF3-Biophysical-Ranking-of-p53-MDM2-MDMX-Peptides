# Experimental Validation Protocol: SPR Competition/Direct Kinetics & Cellular p53 Reactivation Assays

This protocol upgrades the experimental workflow outlined on Slides 10–12 of the proposal to ensure publication-grade kinetic accuracy, control against solubility/immobilization artifacts, and verify on-target `p53–MDM2/MDMX` pathway reactivation.

---

## Phase 1: Recombinant Proteins & Stratified Peptide Synthesis

### 1.1 Receptor Proteins (`MDM2` and `MDMX`)
- **Constructs:**
  - `His6-TEV-MDM2(17-125)` and `His6-TEV-MDM2(1-125)` (canonical human `Q00987`, N-terminal lid absent vs. present).
  - `His6-TEV-MDMX(15-129)` (canonical human `O15151`, p53-binding domain).
- **Expression & QC:** *E. coli* BL21(DE3), IMAC + size-exclusion chromatography (SEC) in `20 mM HEPES pH 7.4, 150 mM NaCl, 1 mM TCEP`. Verify monomeric state via SEC-MALS and molecular mass by LC-MS.

### 1.2 Stratified Peptide Panel ($N \ge 20\text{–}24$)
To avoid **selection bias / range restriction**, synthesize peptides across all predicted AF3 confidence strata (C-terminally amidated `-NH2` and N-terminally acetylated `Ac-` where uncapped end effects are undesired; plus unmodified counterparts where matching AF3 linear predictions):
- **Anchor Controls (Literature SPR $K_d$ Benchmarks):**
  - `PMI` (`TSFAEYWNLLSP`): $K_d \approx 3.4\text{ nM}$ (`MDM2`), $4.2\text{ nM}$ (`MDMX`) [Pazgier et al., *PNAS* 2009]
  - `pDI` (`LTFEHYWAQLTS`): $K_d \approx 3.6\text{ nM}$ (`MDM2`), $6.1\text{ nM}$ (`MDMX`) [Phan et al., *J. Biol. Chem.* 2010]
  - `WT p53(15-29)` (`SQETFSDLWKLLPEN`): $K_d \approx 140\text{ nM}$ (`MDM2`), $270\text{ nM}$ (`MDMX`) [Pazgier et al., *PNAS* 2009]
  - `p53(15-29) 3A mutant` (`SQETASDLAKLAPEN`): non-binder control ($> 100\ \mu\text{M}$)
  - `Scrambled p53` control: sequence-matched zero-pocket-fit negative control
- **Stratified Novel Candidates:** 4–6 High (`ipSAE_min >= 0.72`), 5–6 Medium (`0.55–0.72`), and 5–6 Low/Decoy (`< 0.55`) designed single/double mutants selected **before** wet-lab assay and scored strictly **blinded** to AF3 labels during SPR curve fitting.
- **Purity & Quantification:** $> 95\%$ purity by RP-HPLC, exact mass confirmed by ESI/MALDI-TOF MS, and peptide concentrations calibrated via UV $A_{280}$ absorbance ($\varepsilon_{\text{Trp}} = 5500$, $\varepsilon_{\text{Tyr}} = 1490\ \text{M}^{-1}\text{cm}^{-1}$) or quantitative amino acid analysis (AAA) for Trp/Tyr-depleted mutants (`3A`, non-aromatic negatives).

---

## Phase 2: Surface Plasmon Resonance (`SPR`) Architecture

Dual orthogonal SPR formats mitigate orientation and solubility bias (noting Pazgier et al., *PNAS* 2009 documented solubility curvature at $\mu\text{M}$ concentrations for `pDI` and `Nutlin-3`):

### 2.1 Format A — Direct Kinetic Assay (Immobilized Receptor, Solution Peptide)
- **Chip:** CM5 or NTA/Streptavidin (biotinylated Avi-tag `MDM2(17-125)` / `MDMX(15-129)` immobilized at low density `Rmax <= 30–50 RU` to prevent **mass transport limitation**).
- **Running Buffer:** `10 mM HEPES pH 7.4, 150 mM NaCl, 3 mM EDTA, 0.05% Tween-20 (or P20), 1 mM TCEP, 1–2% DMSO` at `25 °C`, flow rate `30–50 uL/min`.
- **Titration Series:** 8–10 two-fold or three-fold serial dilutions spanning $0.1\times K_d \to 10\times K_d$ (multi-cycle or single-cycle kinetics), double-referenced against blank reference flow cell and buffer-only injections.
- **Readouts:** Global 1:1 Langmuir fit yielding association rate $k_a$ ($k_{\text{on}}$), dissociation rate $k_d$ ($k_{\text{off}}$), kinetic $K_d = k_d/k_a$, and equilibrium steady-state $K_d$ cross-check ($\chi^2 < 5\%$ of $R_{\max}$).

### 2.2 Format B — Solution-Phase Competition SPR (Literature-Compatible $K_i$ / $K_d$)
- Immobilize N-terminally biotinylated `WT p53(15-29)` (`~15–40 RU` on SA/CM5 chip; matching Pazgier et al. 2009).
- Pre-incubate constant `50 nM MDM2` (or `100 nM MDMX`) with varying competitor peptide concentrations (`0.1 nM – 50 uM`) for 30 min at 25 °C, inject at `20 uL/min` (`120 s` association, `240 s` dissociation), regenerate with `10 mM glycine-HCl pH 2.0` or `0.1% SDS` pulse.
- Deduce free `[MDM2]` / `[MDMX]` from standard calibration curves and fit the quadratic Morrison tight-binding equation to obtain true solution $K_i$.

---

## Phase 3: Solution Biophysical Corroboration (FP & Circular Dichroism)
- **Fluorescence Polarization (`FP`) Competition:** Displace `10 nM FITC-p53(15-29)` from `MDM2` / `MDMX` to corroborate SPR ranking without surface immobilization artifacts (`Z'-factor >= 0.7`).
- **Circular Dichroism (`CD`) Spectroscopy:** Measure far-UV spectra (`190–250 nm`) of unbound peptides vs. 1:1 complexes to quantify unbound helical pre-organization ($[\theta]_{222}$), testing whether AF3 misses entropy penalties of disordered peptides.

---

## Phase 4: Cellular On-Target Validation (`p53–MDM2/MDMX` Axis)

Since naked linear 12–15 aa peptides exhibit poor cytosolic entry, test lead candidates alongside **cell-penetrating (`CPP`, e.g., N-terminal `R8` / `TAT` / `Penetratin` or electroporation/nanoparticle delivery)** or **hydrocarbon-stapled derivatives**, using `Nutlin-3a` (MDM2-selective) and `ATSP-7041` / `PMI-CPP` (dual binders) as reference standards.

### 4.1 Isogenic & Genotype-Matched Cell Line Panel
1. `HCT116 TP53+/+` vs. `HCT116 TP53-/-` (proves strictly **p53-dependent** activity, isolating off-target membrane lysis).
2. `SJSA-1` (osteosarcoma, `MDM2`-amplified, WT `TP53`).
3. `MCF-7` or `JEG-3` (WT `TP53`, elevated `MDMX`, discriminates dual MDM2/MDMX inhibitors from MDM2-only agents).

### 4.2 Endogenous Pathway Readouts
1. **Endogenous Co-Immunoprecipitation (`Co-IP`):** Pull down endogenous `MDM2` (clone SMP14/2A10) and `MDMX` (A300-287A) in the presence of proteasome inhibitor `MG132` (`10 uM`, 4 h) to measure displacement of endogenous `p53` without degradation confounding.
2. **Western Blotting:** Quantify total `p53` (`DO-1`), `p21/CDKN1A`, `MDM2` (autoregulatory induction target of activated p53), and loading control (`GAPDH`/`Vinculin`) normalized by densitometry across 6 h and 24 h timepoints.
3. **Dual-Luciferase `p53` Transcriptional Reporter (`PG13-luc` vs. mutant `MG15-luc`):** Quantify dose-response (`EC50`) of p53-responsive promoter activation (`Slide 16` recommendation), controlling transfection efficiency with Renilla luciferase.
4. **Cell Cycle & Apoptosis Flow Cytometry:** Propidium iodide / EdU incorporation (`G0/G1`, `S`, `G2/M`) + Annexin V / DAPI staining (`24–48 h`), checking `G1` checkpoint arrest (`p21`-driven) and selective apoptosis induction strictly in `TP53+/+` over `TP53-/-` cells.
