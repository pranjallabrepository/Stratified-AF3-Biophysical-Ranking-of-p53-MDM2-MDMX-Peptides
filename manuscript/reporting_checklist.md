# Methodological & Reproducibility Reporting Checklist (DOME-ML / Nature Computational Science Adapted)

This checklist documents data provenance, synthetic vs. empirical transparency, statistical rigor, and software reproducibility for *"Beyond Global `ipTM`: A Stratified Computational–Biophysical Framework for Prioritizing p53-Derived Peptide Antagonists of MDM2 and MDMX"*.

---

## 1. Data Provenance & Transparency

- [x] **Canonical Sequences Verified:** `TP53` (`UniProt P04637`, 393 aa), `MDM2` (`Q00987`, 491 aa), and `MDMX/MDM4` (`O15151`, 490 aa) verified with import-time sequence assertions in `src/p53_mdm2_af3/sequences.py`.
- [x] **Experimental Ground-Truth Provenance:**
  - `35` uniform competition SPR peptides (`17 PMI` + `18 p53(17–28)` analogs; `33` quantified pairs + `2` `>375,000 nM` knockouts) transcribed directly from **Li et al. (*J. Mol. Biol.* 2010;398:200–213, PMC2856455, Tables 1 & 3)** into `src/p53_mdm2_af3/literature_benchmarks.py` and `manuscript/supplementary_tables/Table_S4_li2010_uniform_spr_35_peptides.csv`.
  - `10` construct-boundary ITC thermodynamic conditions (`MDM2 17–125`, `MDM2 25–109`, `MDMX 23–111`) transcribed from **Higbee et al. (*J. Mol. Biol.* 2024;436:168626, PMC12624572, Table 1)** into `Table_S6_higbee2024_itc_thermodynamics.csv`.
  - Initial `5`-peptide literature anchors (`PMI`, `pDI`, `pDIQ`, `WT p53(15–29)`, `WT p53(17–28)`) cited cleanly to Pazgier et al. (2009), Phan et al. (2010), and Rasafar et al. (2020).
- [x] **Pilot AI Inputs (`Slide 9`) Clearly Isolated:** Mean global `ipTM` across `5` diffusion models (`PMI = 0.844`, `WT p53 = 0.746`, `Scrambled = 0.352`, `3A = 0.348`) reported explicitly as an empirical seminar pilot.
- [x] **Zero Fabrication Guarantee / Explicit Synthetic Tagging:** `8 x 5 = 40` synthetic AF3 Server ZIP fixtures generated strictly for software round-trip verification carry `is_synthetic = True` in `synthetic_af3_interface_benchmark.csv`, `Table_S8`, the manuscript, figure titles (`[Synthetic Calibration]`), and the Jupyter notebook. No unexecuted prospective wet-lab SPR or AF3 Server predictions are presented as real observations.

---

## 2. Algorithmic Non-Leakage & Optimization Hygiene

- [x] **Structure-Free Prior Evaluated Blind Without Fit Tuning:** Weights (`0.65 / 0.25 / 0.10` in `biophysics.py`) and published physical constants (`Pace & Scholtz 1998`, `Kyte–Doolittle`, `Henderson–Hasselbalch`) were fixed *a priori* from structural biology literature without fitting regression weights onto `Li et al. (2010)` or `Higbee et al. (2024)`.
- [x] **Subgroup Stratification Reported Without Cherry-Picking:** Both strong subgroups (`Fixed-Length Ala Scan`, $\rho = 0.843$) and failure modes (`Truncations`, $\rho = 0.301$; `Helix Propensity Alone`, $\rho = -0.008$) are reported side-by-side (`Table 2`, `Figure 4B`).
- [x] **Censored Knockout Handling Reported Twice:** Evaluations excluding `F19A/W23A` (`n = 33`) and including censored upper bounds at `500,000 nM` (`n = 35`) are both disclosed cleanly.

---

## 3. Statistical Rigor & Selection-Bias Prevention

- [x] **Rank & Linear Metrics Reported Together:** Spearman $\rho$, Kendall $\tau$, Pearson $r(pK_d)$, Top-5 hit enrichment, and thresholded ROC-AUC reported with `2,000`-replicate percentile bootstrap 95% confidence intervals and `2,000`-permutation two-sided $p$-values (`spr_evaluation.py`).
- [x] **Monte Carlo Power & Sensitivity Disclosures:** All random seeds (`seed = 42`), population parameters ($N_{\text{pop}} = 120$, Cholesky bivariate Gaussian transform, `2,000` trials primary / `800` sensitivity grid), and full 45-condition sensitivity results are archived in `Table_S7`.

---

## 4. Software & Notebook Reproducibility

- [x] **Pinned Runtime Stack (`pyproject.toml`):** Python `3.12`, `numpy`, `scipy`, `pandas`, `scikit-learn`, `pyyaml`, `matplotlib`, `jupyter`, `nbconvert`.
- [x] **Automated Unit & Integration Testing:** `pytest -v` (`14/14` passing tests covering canonical sequences, non-canonical AA rejection, motif QC, AF3 Server dialect validation, exact `ipSAE`/`ipSAE2`/`LIS`/`pDockQ2` corner math, ZIP/mmCIF parsing, Monte Carlo attenuation, SPR QC flags, `Li et al. 2010` integrity, and `Higbee et al. 2024` ITC values).
- [x] **Executed Notebook & Vector Figures:** `notebooks/p53_mdm2_af3_analysis_and_publication_figures.ipynb` executed top-to-bottom (`9/9` code cells, zero errors) regenerating all statistics and 300 DPI PNG + vector PDF figures (`fig1`–`fig4`).
