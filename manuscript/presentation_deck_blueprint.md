# Enhanced Seminar & Defense Presentation Deck (18 Slides)

**Title:** *Can AI Predict Protein–Protein Interactions? Upgrading AlphaFold 3 Peptide Affinity Ranking for the p53–MDM2/MDMX Oncogenic Checkpoint*  
**Author:** Pranjal Kumar Singh (*ST4Health M1 Biology Advanced — Extended Computational & Validation Framework*)

---

### Slide 1 — Title & Upgraded Study Framing
- **Title:** Can AlphaFold 3 Quantitatively Rank p53-Derived Peptide Binders to MDM2 and MDMX?
- **Core Objective:** Transition from qualitative binary binder triage toward an unbiased, structure + biophysics ranking framework feeding blinded Surface Plasmon Resonance (`SPR`) and isogenic `p53` pathway validation.

### Slide 2 — Clinical Biology & Dual Negative Regulation (`TP53`, `MDM2`, `MDMX`)
- ~50% of human cancers preserve wild-type `TP53` (`P04637`) but silence p53 via `MDM2` (`Q00987`, E3 ubiquitin ligase + TAD masking) and `MDMX/MDM4` (`O15151`, RING stabilizer + TAD masking).
- Inhibiting only `MDM2` (`Nutlin-3a`) suffers resistance in `MDMX`-high tumors due to 4 pocket substitutions (`L54M`, `F86L`, `H96P`, `I99L`). Dual-acting peptide antagonists (`PMI`, `pDI`, `ATSP-7041`, `ALRN-6924`) overcome this escape.

### Slide 3 — Structural Basis: The `Phe19–Trp23–Leu26` Amphipathic Helix Triad
- `p53(15–29)` (`SQETFSDLWKLLPEN`) forms a short $\alpha$-helix binding the deep hydrophobic `MDM2(17–125)` cleft (`PDB: 1YCR`).
- High-affinity peptides extend C-terminal helicity (`Pro27` substitution) and add `Tyr22` (`PMI Tyr6`) cation-$\pi$ contacts to `Lys94`/`Lys93` (`PMI` $K_d = 3.4\text{ nM}$, $41\times$ tighter than `WT p53` $140\text{ nM}$).

### Slide 4 — Original Research Question & Upgraded Testable Hypotheses
- **RQ:** Can AF3 confidence metrics—augmented with residue-level PAE geometry and sequence biophysics—rank novel p53-derived variants accurately enough to prioritize wet-lab synthesis?
- **H1 (Coarse Triage):** Multi-metric `ipSAE_min`, `pDockQ2_min`, and `LIS` outperform global `ipTM` on `<20`-residue peptides by eliminating disordered flanking-tail dilution.
- **H2 (Fine Ranking & Anti-Bias):** Across an unbiased stratified 24-peptide synthesis panel, Spearman $\rho$ against SPR $pK_d$ recovers true ranking validity without ceiling saturation or range-restriction attenuation.

### Slide 5 — Original Slide 9 Pilot Evidence: Proof of Coarse Discrimination
- Embed visual: [`fig1_pilot_and_structural_rationale.png`](figures/fig1_pilot_and_structural_rationale.png) (Panel A).
- Empirical AF3 `ipTM` (5 samples, 1 seed): `PMI = 0.844`, `WT p53(15-29) = 0.746`, `Scrambled = 0.352`, `3A mutant = 0.348`.
- **Key Takeaway:** Clear $\approx 0.40$ gap separates active binders from non-binders—but separating `3 nM` vs `140 nM` vs single-point affinity mutants demands deeper evaluation.

### Slide 6 — Seven Critical Pitfalls Diagnosed in the Original Protocol
1. **`ipTM != ΔG` / affinity** (calibrated to interface placement TM-score).
2. **Short-chain TM suppression:** AF3 suppresses `chain_ptm < 0.05` below `20 tokens` (all 12–15 aa peptides).
3. **Construct-length artifact:** Full-length `p53` (`393 aa`) / `MDM2` (`491 aa`) dilutes `ipTM`, whereas `25–109` omits the autoinhibitory lid (`1–24`).
4. **Fine-mutant ceiling effect** (`Cia et al., 2026`).
5. **Single-seed diffusion variance** (5 samples from 1 seed).
6. **Range-restriction selection bias** from synthesizing only top-`ipTM` peptides.
7. **Missing `MDMX` paralog & non-canonical stapling constraint** on AF3 Server.

### Slide 7 — Architecture Upgrade: Three Standardized Receptor Constructs
- Every candidate peptide is modeled symmetrically across:
  1. `MDM2_core_17_125` (109 aa, `1YCR` cleft)
  2. `MDM2_lid_1_125` (125 aa, dynamic N-terminal lid intact)
  3. `MDMX_core_15_129` (115 aa, dual-target paralog screen)
- Plus local diagnostic controls (`MDM2_full`, full-length `TP53`) verifying construct scaling stability.

### Slide 8 — Beyond `ipTM`: Residue-Level `ipSAE`, `ipSAE2`, `pDockQ2` & `LIS`
- Exact formulas implemented in `src/p53_mdm2_af3/interface_scoring.py`:
  - **`ipSAE` / `ipSAE2`** (Dunbrack 2025/2026): interchain PAE `< 10 Å`, length scale $d_0(n_i)$ ignoring non-contact tails.
  - **`pDockQ2`** (Zhu et al., *Bioinformatics* 2023): sigmoidal interface $C_\beta$ `< 8 Å` contact × PAE × pLDDT score (`0.23` CAPRI threshold).
  - **`LIS`** (Kim et al., 2024): dense inter-chain confidence average (`PAE < 12 Å`).

### Slide 9 — Rational 49-Peptide Stratified Library (`fig1` Panel B)
- Embed [`fig1_pilot_and_structural_rationale.png`](figures/fig1_pilot_and_structural_rationale.png) (Panel B).
- 7 balanced strata: Literature Strong/Moderate Anchors (`PMI`, `pDI`, `pDIQ`, `WT 15-29`, `WT 17-28`), Negative Controls (`3A`, triad-free `Scrambled WLFTLSPDQESLEKN`, `PMI-3A`), Weak Knockouts (`F19A`, `W23A`, `L26A`, `W23G`), Rational Helix Upgrades (`P27A/S`, `L22Y`), Flanking Modulators, and Subtle Gray-Zone Mutants (`F19Y`, `W23F`, `L26I/V/F`).

### Slide 10 — Sequence Biophysics & Literature Quantitative Benchmark Validation
- Quantitative literature anchors (`N=5` MDM2 $K_d$/$\text{IC}_{50}$ from `3.4 nM` to `460 nM`) correlate with our structure-free triad + Pace–Scholz helicity prior at Spearman $\rho = 0.800$ and Pearson $r(\log_{10} K_d) = 0.946$ (`ROC-AUC = 1.000` at $\le 50\text{ nM}$).
- Note AF3 Server limitation: hydrocarbon staples (`ATSP-7041`) require local AF3 `userCCD` ligand definitions rather than standard server canonical sequences.

### Slide 11 — Automated AF3 Server Batch Export & ZIP/mmCIF Pipeline Validation
- Embed [`fig2_interface_metrics_and_selection_bias.png`](figures/fig2_interface_metrics_and_selection_bias.png) (Panel A).
- Automated JSON generator creates daily-quota-compliant (`<= 30 jobs/file`) AlphaFold Server batches (`pilot` + `spr_panel_24`).
- End-to-end verification on calibrated synthetic ZIP fixtures (`5 samples/job`) confirms zero-floor rejection of `W23A`, `Scrambled`, and `3A mutant` (`ipSAE_min = 0.000`, `pDockQ2 = 0.000`) while separating strong vs gray-zone interfaces.

### Slide 12 — Quantitative Proof of Range-Restriction Bias (`fig2` Panel B)
- Embed [`fig2_interface_metrics_and_selection_bias.png`](figures/fig2_interface_metrics_and_selection_bias.png) (Panel B).
- **Monte Carlo Simulation (2,000 trials, true $\rho = 0.72$):**
  - Top-30% truncated selection loses $\Delta\rho = -0.276$ (`power = 0.241` at $N=10$, `0.580` at $N=24$).
  - Quartile-stratified **$N = 24$ synthesis panel** achieves $\rho = 0.705$ (`IQR = 0.143`) with **`98.6%` power**.

### Slide 13 — Dual-Target MDM2/MDMX Selectivity & Aqueous Formulation Map
- Embed [`fig3_dual_target_and_workflow.png`](figures/fig3_dual_target_and_workflow.png) (Panels A & B).
- Flags candidates preserving dual affinity (`PMI`, `pDI`, `p53_L22Y_P27S`) vs `MDMX`-penalized bulky mutants (`p53_L26F`) and flags low-charge hydrophobic peptides (`pDI_E4W`, `PMI_Y6L`) for DMSO solubility QC before SPR.

### Slide 14 — Upgraded Wet-Lab Validation I: Orthogonal SPR, FP & CD Spectroscopy
- **SPR Direct (`His/Avi-MDM2/X` immobilized $\le 50\text{ RU}$) + Competition (`biotin-WT p53` chip):** Yields both kinetic rates ($k_a, k_d$) and solution $K_i$ with Hill-slope/mass-transport QC (`qc_spr_kinetics`).
- **AAA / Dry-Mass Normalization** for non-aromatic controls (`3A`, `W23A`).
- **FP Competition + Far-UV CD ($[\theta]_{222}$)** to quantify unbound helical pre-organization penalty ($-T\Delta S$).

### Slide 15 — Upgraded Wet-Lab Validation II: Isogenic Cellular & Mechanistic Readouts
- Test CPP-conjugated (`TAT`/`R8`) or stapled derivatives across:
  - `HCT116 TP53+/+` vs. `HCT116 TP53-/-` (proves strictly p53-dependent cytotoxicity)
  - `SJSA-1` (`MDM2`-amplified) & `MCF-7` (`MDMX`-elevated), benchmarked vs. `Nutlin-3a` and `ATSP-7041`.
- Endogenous Co-IP (`+MG132`), Western blot (`p53`, `p21`, `MDM2`), `PG13-luc` transcriptional reporter, and Annexin-V/EdU cell-cycle flow cytometry (`G0/G1` arrest vs apoptosis).

### Slide 16 — Open-Source Reproducibility & Repository Deliverable
- `github.com/pranjallabrepository/p53-mdm2-af3-ppi-ranking`
- CLI commands: `design-library`, `export-af3`, `score-af3`, `evaluate-spr`, `simulate-bias`; `11/11` `pytest` tests passing.

### Slide 17 — Expected Experimental Outcomes & Falsification Criteria
- **Success Criterion:** Stratified $N=24$ blinded SPR yields Spearman $\rho \ge 0.65$ ($p < 0.001$) and Top-5 enrichment $> 2.0\times$ for dual sub-50 nM hits.
- **Constructive Falsification:** If AF3 ranks poorly among $K_d \in [3, 500]\text{ nM}$ single mutants despite separating controls, CD + PAE diagnostics isolate whether missing unbound entropy or receptor lid dynamics caused failure.

### Slide 18 — Summary & Immediate Next Actions
1. Submit exported `results/af3_server_batches/*.json` to `alphafoldserver.com` (multi-seed runs).
2. Score returned ZIPs via `p53-mdm2-pipeline score-af3`.
3. Synthesize the stratified 24-peptide panel and run blinded SPR + isogenic `TP53` cellular assays.
