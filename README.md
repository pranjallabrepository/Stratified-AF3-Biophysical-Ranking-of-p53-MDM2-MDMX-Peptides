# Can AlphaFold 3 Rank p53-Derived Peptide Binders to MDM2 and MDMX?

**Isolated Computational Pipeline, Scientific Critique, Experimental Validation Suite, and Publishable Manuscript**  
*Built around the ST4Health M1 research question: evaluating whether structure-based deep learning confidence scores can prioritize p53-derived peptide antagonists of the p53–MDM2/MDMX oncogenic checkpoint prior to solid-phase peptide synthesis and Surface Plasmon Resonance (SPR) affinity measurement.*

> **Important Epistemic & Scope Notice**
> - **Experimental / AF3 Pilot Figures Quoted Directly from Project Slides:** Mean AF3 `ipTM` scores reported on Slide 9 of the proposal deck (`PMI = 0.844`, `WT p53 (15-29) = 0.746`, `Scrambled = 0.352`, `3A mutant = 0.348` across 5 diffusion samples) are reproduced verbatim from the user's pilot data.
> - **Literature Kd/IC50 Baselines:** Known peptide binding constants (`WT p53(15-29)`, `PMI`, `N8A-PMI`, `pDI`, `pDIQ`) come directly from published SPR, FP, and ITC studies, including the uniform **35-peptide competition SPR benchmark** from **Li et al. (*J. Mol. Biol.* 2010;398:200–213, PMC2856455)** and **Higbee et al. (*J. Mol. Biol.* 2024;436:168626, PMC12624572)**.
> - **In Silico Pipeline Verification (`results/`):** Because local AlphaFold 3 weights/GPU checkpoints and prospective wet-lab SPR runs are external to this compute environment, the automated pipeline validates deterministic **biophysical priors against all 35 Li et al. SPR peptides** ($\rho = 0.660$ on $n=33$ quantified; $\rho = 0.843$, ROC-AUC $= 1.000$ on $n=23$ fixed-length Ala-scans), **40 calibrated synthetic PAE + mmCIF unit fixtures** (`is_synthetic=True`), and **45-regime Monte Carlo power/selection-bias simulations**, alongside exporting **148 paired AlphaFold Server (`dialect: "alphafoldserver"`, `version: 1`) batch jobs**.

---

## Core Scientific Upgrade Over Naive `ipTM` Ranking

1. **Multi-Metric PAE + Coordinate Rescoring (`ipSAE`, `ipSAE2`, `pDockQ2`, `LIS`, `chain_pair_iptm`)**:
   - Standard AF3 `ipTM` scales `d0` by total complex length and suffers from short-chain TM-score suppression (`pTM < 0.05` below 20 tokens) and disordered tail dilution (`MDM2` lid `1–24`, acidic/RING regions `126–491`, or full-length `TP53` `393 aa`).
   - We compute residue-level PAE scores (`ipSAE_min`, `ipSAE_max`, `ipSAE_d0dom`, `ipSAE2`), `pDockQ2` (Zhu et al., *Bioinformatics* 2023), and `LIS` (Kim et al., 2024) directly from AF3 `*_confidences.json` and `*_model.cif` across multi-seed ensembles (`5 seeds × 5 samples = 25 models`).
2. **Biophysical & Developability Rescoring (`biophysics.py`, `literature_benchmarks.py`)**:
   - Addresses Cia et al. (*FEBS Letters* 2026) showing confidence-head saturation on point mutants: combines triad anchor fit (`F19/W23/L26`), Pace–Scholz $\alpha$-helix propensity, Kyte–Doolittle hydropathy, net charge / `pI`, secondary `L22Y`/`P27` stabilization, and proteolytic/solubility alerts—verified blind against 35 uniform competition SPR peptides (`Li et al., 2010`).
3. **Dual-Target (`MDM2` & `MDMX/MDM4`) Panel**:
   - Targets canonical human `MDM2` (`Q00987`, `17–125` & lid-bearing `1–125` & `25–109`) **and** human `MDMX/MDM4` (`O15151`, `15–129`), preventing `MDMX`-driven resistance (`L54M`, `F86L`, `H96P`, `I99L`).
4. **Anti-Selection-Bias Validation (`spr_evaluation.py`)**:
   - Quantifies why selecting only top-ranked AI hits for SPR introduces acute **range-restriction bias** (`N = 24`: Spearman $\rho$ drops from `0.709` [power `0.990`] to `0.427` [power `0.579`]), providing a stratified `24`-peptide synthesis panel and kinetic QC metrics.

---

## Repository Layout

```text
p53-mdm2-af3-ppi-ranking/
├── configs/
│   └── default.yaml                 # Receptor constructs, scoring thresholds, variant & SPR settings
├── docs/
│   ├── 01-scientific-critique-and-upgrade.md
│   ├── 02-experimental-protocol-spr-and-cell-assays.md
│   ├── 03-interface-scoring-theory.md
│   └── references.md
├── notebooks/
│   └── p53_mdm2_af3_analysis_and_publication_figures.ipynb  # Executed end-to-end analysis notebook
├── manuscript/
│   ├── manuscript.md                # Full publication-ready research article (Markdown)
│   ├── manuscript.tex               # Complete LaTeX source
│   ├── manuscript.pdf               # Compiled 11-page camera-ready PDF manuscript
│   ├── cover_letter.md              # Journal submission cover letter
│   ├── reporting_checklist.md       # DOME-ML / Nature Computational Science reproducibility checklist
│   ├── supplementary_information.md # Detailed supplementary methods, protocols & index
│   ├── references.bib               # Verified 20-citation BibTeX bibliography
│   ├── presentation_deck_blueprint.md # Upgraded 18-slide defense & seminar deck
│   ├── supplementary_tables/        # Machine-readable CSV Supplementary Tables S1-S8
│   └── figures/                     # 4 multi-panel 300 DPI PNG + vector PDF figures
├── results/
│   ├── af3_server_batches/          # 148 paired AF3 Server jobs (pilot, 24-SPR, Li 2010 35-SPR)
│   ├── library/                     # Designed 50-variant library & stratified 24-peptide panel
│   ├── analysis/                    # Li 2010 SPR, Higbee 2024 ITC, sensitivity grid, synthetic ZIP benchmarks
│   └── reports/                     # Machine-generated JSON/Markdown summary reports
├── scripts/
│   ├── run_pipeline.py              # Reproducible end-to-end driver script
│   └── generate_figures.py          # Publication 300 DPI PNG + PDF figure generator
├── src/p53_mdm2_af3/
│   ├── sequences.py                 # Verified UniProt P04637 (TP53), Q00987 (MDM2), O15151 (MDMX) & anchors
│   ├── literature_benchmarks.py     # Li et al. (2010) 35-peptide SPR & Higbee et al. (2024) ITC datasets
│   ├── variant_designer.py          # Curated 50-variant library, combinatorial helix & negative controls
│   ├── af3_io.py                    # AlphaFold Server JSON builder, AF3 converter validator & ZIP parser
│   ├── interface_scoring.py         # ipSAE, ipSAE2, ipSAE_d0dom, pDockQ2, LIS, pocket geometry metrics
│   ├── biophysics.py                # Triad motif, Pace-Scholz helix, charge, GRAVY, MDMX selectivity proxies
│   ├── spr_evaluation.py            # Spearman rho, bootstrap CIs, range-restriction simulator, stratified selector
│   └── cli.py                       # Unified CLI (`design-library`, `export-af3`, `score-af3`, `evaluate-spr`)
└── tests/                           # 14 unit/integration pytest checks
```

---

## Quick Start

```bash
# 1. Create virtual environment and install dependencies
uv venv .venv
source .venv/bin/activate
uv pip install -e ".[dev,notebook]"

# 2. Run unit and integration tests (14 tests)
pytest -v

# 3. Run the complete offline pipeline + generate Figures 1-4
python scripts/run_pipeline.py
python scripts/generate_figures.py

# 4. Execute reproducible Jupyter Notebook
jupyter nbconvert --to notebook --execute --inplace notebooks/p53_mdm2_af3_analysis_and_publication_figures.ipynb

# 5. Score real downloaded AlphaFold Server ZIP archives & merge with experimental SPR Kd CSV
p53-mdm2-pipeline score-af3 --input-dir path/to/af3_zips --out results/analysis/af3_live_scores.csv
p53-mdm2-pipeline evaluate-spr --scores results/analysis/af3_live_scores.csv --spr path/to/spr_kd.csv --out results/analysis/spr_validation.json
```

---

## License

MIT License.
