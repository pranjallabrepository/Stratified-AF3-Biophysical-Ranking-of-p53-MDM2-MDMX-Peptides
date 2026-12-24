# Pipeline Run Summary Report

- **Designed Library Size:** 50 unique canonical p53/PMI/pDI variants
- **Stratified SPR Panel Selected:** 24 peptides across High/Moderate/GrayZone/Negative strata
- **AlphaFold Server JSON Batches Exported:** 9 files in `results/af3_server_batches/`
- **Literature Benchmark (`N=5`) BioPrior vs MDM2 Kd:** Spearman `rho = 0.8` (permutation `p = 0.13886`)
- **Li et al. (2010) Uniform SPR Quantified (`N=33`) BioPrior vs MDM2 Kd:** Spearman `rho = 0.6595` (`95% CI [0.3733, 0.8238]`, `p = 2.983e-05`, ROC-AUC `= 0.9583`)
- **Li et al. (2010) Fixed-Length Ala Scan (`N=23`):** Spearman `rho = 0.8428`, ROC-AUC `= 1.0`
- **Selection-Bias Simulation (`true rho = 0.72`, `N = 24`):** Stratified `rho = 0.7092` (power `0.9895`) vs. Top-30% truncated `rho = 0.4272` (power `0.579`).

> Synthetic AF3 fixture ZIPs in `results/analysis/synthetic_af3_fixtures/` validate the full ZIP + PAE + mmCIF scoring pipeline; replace or augment with real AF3 Server ZIP downloads via `p53-mdm2-pipeline score-af3`.
