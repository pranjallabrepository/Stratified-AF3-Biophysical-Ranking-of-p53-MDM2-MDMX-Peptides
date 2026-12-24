# Cover Letter for Journal Submission

December 24, 2026  

**To:** Editorial Board, *Journal of Chemical Information and Modeling* / *Nucleic Acids Research* / *Journal of Molecular Biology*  
**Subject:** Submission of Original Research Article: *"Beyond Global ipTM: A Stratified Computational–Biophysical Framework for Prioritizing p53-Derived Peptide Antagonists of MDM2 and MDMX"*  

Dear Editors,

We submit our original manuscript, *"Beyond Global `ipTM`: A Stratified Computational–Biophysical Framework for Prioritizing p53-Derived Peptide Antagonists of MDM2 and MDMX,"* for consideration as a computational structural biology and quantitative drug discovery research article.

Structure foundation models such as AlphaFold 3 (`AF3`) have seen explosive adoption across peptide drug discovery pipelines targeting the `p53–MDM2/MDMX` checkpoint (`TP53`, UniProt `P04637`). While pilot screens readily show that global interface predicted TM-score (`ipTM`) separates known helical antagonists (`PMI = 0.844`) from triad-ablated controls (`0.348–0.352`), relying naively on raw `ipTM` and top-ranked synthesis cohorts suffers from four severe methodological failure modes: short-chain TM-score suppression (`<20` tokens), point-mutant confidence head saturation, neglect of unbound helical conformational entropy (`-TdΔS`), and acute statistical range-restriction attenuation during Surface Plasmon Resonance (`SPR`) validation.

In this study, we provide both the open-source computational framework (`p53-mdm2-af3-ppi-ranking`, accompanied by a fully executed end-to-end Jupyter Notebook) and four concrete scientific contributions of immediate interest to computational structural biologists and chemical biologists:

1. **Rigorous Retrospective Evaluation Across 35 Assay-Uniform Competition SPR Peptides (`Li et al., 2010`):** Evaluating sequence-based pharmacophore + Pace–Scholz helicity scoring blind across `33` quantified peptides (and `35` total including censored `F19A/W23A` knockouts) yields Spearman $\rho = 0.660$ (`p = 2.98e-05`, `ROC-AUC = 0.958` at $K_d \le 50\text{ nM}$) overall and $\rho = 0.843$ (`ROC-AUC = 1.000`) across `23` fixed-length alanine-scan analogs—while cleanly isolating the mechanistic failure mode on truncated peptides (`rho = 0.301`) and non-contact helical super-agonism (`N8A-PMI`, `0.49 nM`).
2. **Paralog Selectivity & Construct-Boundary Thermodynamics (`MDM2` vs. `MDMX` & `Higbee et al., 2024`):** We document high cross-paralog rank conservation ($\rho = 0.978$, `n = 33`), pinpoint rare specificity inversions (`PMI_L10A`), and quantify why modeling both lid-free (`17–125`, `25–109`) and lid-bearing (`1–125`) `MDM2` domains alongside `MDMX(15–129)` captures conformational entropy relief (`-TdΔS = -2.79 kcal/mol` for `P27A`).
3. **Exact PAE/mmCIF Rescoring & Reproducible AlphaFold Server Automation:** Our Python pipeline automates schema-strict AlphaFold Server JSON exports across `148` paired jobs (`pilot`, `24`-peptide stratified panel, and all `35` `Li et al.` SPR benchmarks) and computes residue-pair `ipSAE`, `ipSAE2`, `pDockQ2`, `LIS`, and `14`-pocket contact geometry—verified on 40 transparently labeled synthetic 5-model archives.
4. **Statistical Quantification of Top-k Range Restriction Across 45 Regimes:** Through 2,000-replicate Monte Carlo trials, we show that synthesizing only top-30% AI hits slashes observed Spearman $\rho$ by `-0.282` (`N = 24`: power drops from `99.0%` down to `57.9%`), delivering a pre-selected quartile-stratified `24`-peptide synthesis panel and low-$R_{\max}$ SPR / isogenic `TP53+/+` vs. `TP53-/-` cellular SOPs.

This manuscript and software repository are original, have not been published previously, and are not under consideration elsewhere. All underlying code, automated unit tests (`14` passing tests), AlphaFold Server batches, machine-readable Supplementary Tables (`S1–S8`), and our executed Jupyter Notebook are openly accessible at `https://github.com/pranjallabrepository/p53-mdm2-af3-ppi-ranking`.

We thank the Editors and Reviewers for their consideration and look forward to your evaluation.

Sincerely,  

**Pranjal Kumar Singh**  
`https://github.com/pranjallabrepository/p53-mdm2-af3-ppi-ranking`
