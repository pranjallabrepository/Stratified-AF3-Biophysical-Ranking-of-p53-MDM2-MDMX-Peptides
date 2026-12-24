# Supplementary Information: Computational Methods, Batch Workflows & Wet-Lab SOPs

**Manuscript:** *Beyond Global `ipTM`: A Stratified Computational–Biophysical Framework for Prioritizing p53-Derived Peptide Antagonists of MDM2 and MDMX*

---

## Supplementary Note S1: Step-by-Step AlphaFold Server & Open-Source AF3 Execution

Because live `AF3` Server GPU inference runs externally, deterministic submission-ready JSON batches conforming strictly to DeepMind's `alphafoldserver` dialect (`version: 1`, `<= 30 jobs/file`, `< 5,000 tokens/job`) were generated under `results/af3_server_batches/`:

1. **Pilot Multi-Construct Suite (`pilot_3receptors_10peptides_01.json`, 30 jobs):** Pairs 10 core peptides (`PMI`, `pDI`, `pDIQ`, `WT_p53_15_29`, `WT_p53_17_28`, `p53_P27A`, `p53_L22Y_P27A`, `p53_3A_mutant`, `Scrambled_p53_control`, `PMI_3A_mutant`) across `MDM2_core_17_125`, `MDM2_lid_1_125`, and `MDMX_core_15_129`.
2. **Stratified Dual-Target Validation Suite (`spr_panel_24_mdm2_mdmx_01.json` [30 jobs] and `_02.json` [18 jobs]):** Pairs the complete unbiased 24-peptide wet-lab panel cleanly against both `MDM2_core_17_125` and `MDMX_core_15_129`.
3. **`Li et al. (2010)` Uniform SPR Calibration Suite (`li2010_spr35_benchmark_01..03.json`, 70 jobs across 3 files):** Pairs all 35 `Li et al. (2010)` (`PMC2856455`) peptides directly against exact `MDM2_core_25_109` (`85 aa`) and `MDMX_core_15_129` (`115 aa`), enabling exact retrospective benchmarking of live AF3 `ipSAE`/`pDockQ2`/`LIS` against competition SPR $K_d$.
4. **Construct-Dilution Diagnostic Inputs (`local_af3_construct_diagnostics/*.json`, dialect `alphafold3`, `version: 4`):** Benchmarks `MDM2_core` (`109 aa`) vs. `MDM2_full` (`491 aa`) and full-length `TP53` (`P04637`, `393 aa`).

**Execution & Analysis Commands:**
```bash
# 1. Score downloaded AF3 Server ZIP archives (PAE + mmCIF + confidence extraction)
.venv/bin/p53-mdm2-pipeline score-af3 --input-dir outputs/af3_raw_zips --out results/analysis/af3_live_scores.csv

# 2. Evaluate blinded live scores against experimental SPR Kd constants
.venv/bin/p53-mdm2-pipeline evaluate-spr \
    --scores results/analysis/af3_live_scores.csv \
    --spr path/to/blinded_spr_results.csv \
    --score-col ipsae_min_mean \
    --out results/analysis/spr_validation.json
```

---

## Supplementary Note S2: Complete Parameter Specification & Cryptic Triad QC Case Study

- **Biophysics Parameters (`src/p53_mdm2_af3/biophysics.py`):**
  - Terminal pKa equilibria: uncapped N-terminal amine (`pKa = 8.0`), C-terminal carboxyl (`pKa = 3.1`), side-chain constants (`D: 3.9, E: 4.1, C: 8.3, Y: 10.1, H: 6.0, K: 10.5, R: 12.5`).
  - Pocket-weight priors: `Pocket-1 = {F: 1.00, Y: 0.65, W: 0.45, L: 0.25, I: 0.20, M: 0.20}`, `Pocket-2 = {W: 1.00, Y: 0.45, F: 0.35}`, `Pocket-3 = {L: 1.00, F: 0.75, I: 0.72, M: 0.65, V: 0.62, W: 0.55}`.
- **Cryptic Triad Elimination During Negative Control Design:** When constructing a composition-matched scramble of `WT p53(15–29)`, a naive random permutation created a cryptic `(W7)–X3–(F11)–X2–(L14)` hydrophobic triad capable of residual cleft binding. Automated triad-motif filtering identified and replaced the decoy with `WLFTLSPDQESLEKN`, verified triad-free (`triad_anchor_score = 0.000`, central helix-breaking `Pro7`).

---

## Supplementary Note S3: Wet-Lab SPR, FP, Circular Dichroism & Cellular Protocols

1. **Direct Kinetic SPR Format:** Immobilize N-terminally biotinylated Avi-tagged `His6-TEV-MDM2(17–125)`, lid-retaining `MDM2(1–125)`, and `MDMX(15–129)` on Streptavidin/NTA sensors at low density ($R_{\max} \le 30\text{–}50\text{ RU}$) in `10 mM HEPES pH 7.4, 150 mM NaCl, 3 mM EDTA, 0.05% P20, 1 mM TCEP, 1–2% DMSO` at `25 °C`, `30–50 uL/min`. Require 1:1 Langmuir $\chi^2 < 5\%$ of $R_{\max}$, association rate $k_a \le 10^7\ \text{M}^{-1}\text{s}^{-1}$, steady-state vs. kinetic $K_d$ ratio $\in [0.5, 2.0]$, and equilibrium Hill slope $n_H \in [0.7, 1.4]$ (`qc_spr_kinetics`).
2. **Solution-Phase Competition SPR Format (Literature-Compatible $K_i$):** Immobilize biotinylated `WT p53(15–29)` (`15–40 RU`), equilibrate `50 nM MDM2` or `100 nM MDMX` against serial dilutions of soluble peptide competitor (`0.1 nM – 50 uM`), and solve via Morrison tight-binding fit (`Pazgier et al., 2009`; `Li et al., 2010`).
3. **Peptide Concentration Calibration (`AAA`):** Never quantify `Trp`/`Tyr`-depleted controls (`p53_3A_mutant`, `W23A`, `W23G`) solely via UV $A_{280}$; verify working concentration via RP-HPLC purity (`>95%`) + gravimetric peptide content / Amino Acid Analysis (`AAA`).
4. **Orthogonal Optical Assays:** `10 nM FITC-p53(15–29)` Fluorescence Polarization (`Z'-factor >= 0.7`) and far-UV Circular Dichroism (`190–250 nm`, $[\theta]_{222}$ molar ellipticity) comparing free peptide vs. 1:1 complex helicity.
5. **Isogenic Cellular Specificity Panel:** Test stabilized/CPP-tagged leads (`R8`/`TAT` or `i, i+7` stapled analogs) alongside `Nutlin-3a` and `ATSP-7041` in matched `HCT116 TP53+/+` vs. `HCT116 TP53-/-`, `MDM2`-amplified `SJSA-1`, and `MDMX`-elevated `MCF-7`/`JEG-3` via endogenous `Co-IP` (`+10 uM MG132`, 4 h), `p53` (`DO-1`)/`p21`/`MDM2` Western blots, `PG13-luc`/`MG15-luc` reporter assays, and Annexin-V/PI flow cytometry.

---

## Supplementary Tables Index (`manuscript/supplementary_tables/`)

All machine-readable CSV datasets underlying the main tables and Figures 1–4 are archived verbatim under `manuscript/supplementary_tables/`:

| File | Description | Rows |
|---|---|---:|
| `Table_S1_receptor_constructs.csv` | Standardized human `MDM2` & `MDMX` domain constructs, lengths, lid status, local pocket indices, and sequences | 7 |
| `Table_S2_curated_variant_library.csv` | Complete curated 50-variant peptide library spanning 7 strata with sequences, MW, pI, charge, GRAVY, helicity, and priors | 50 |
| `Table_S3_stratified_spr_panel_24.csv` | Unbiased 24-peptide wet-lab SPR synthesis panel selected via stratified quota design | 24 |
| `Table_S4_li2010_uniform_spr_35_peptides.csv` | All 35 peptides from `Li et al. (2010)` (`PMC2856455`) with experimental SPR `Kd`, $\Delta G$, $\Delta\Delta G$, and computed biophysics | 35 |
| `Table_S5_li2010_subgroup_validation.csv` | Complete statistical evaluation matrix (`n = 13` cohorts/metrics) with Spearman $\rho$, bootstrap 95% CIs, permutation $p$, Kendall $\tau$, ROC-AUC, Top-5 enrichment | 13 |
| `Table_S6_higbee2024_itc_thermodynamics.csv` | Construct-boundary ITC measurements (`298.15 K`) for `WT` vs `P27A` across `MDM2(17–125)`, `MDM2(25–109)`, and `MDMX(23–111)` | 10 |
| `Table_S7_selection_bias_sensitivity_grid.csv` | 45-condition Monte Carlo sensitivity grid across $\rho_{\text{true}} \in \{0.55, 0.72, 0.85\}$, truncation cutoffs `20%, 30%, 50%`, and `N = 10..32` | 45 |
| `Table_S8_synthetic_af3_zip_calibration.csv` | Multi-metric PAE/mmCIF scoring outputs across 8 calibrated synthetic AF3 ZIP jobs (`5` diffusion samples/job, `is_synthetic = True`) | 8 |
