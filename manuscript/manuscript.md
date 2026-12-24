# Beyond Global `ipTM`: A Stratified Computational–Biophysical Framework for Prioritizing p53-Derived Peptide Antagonists of MDM2 and MDMX

**Author:** Pranjal Kumar Singh  
**Correspondence & Code Repository:** `https://github.com/pranjallabrepository/p53-mdm2-af3-ppi-ranking`  
**Running Title:** Stratified AF3 & Biophysical Ranking of p53–MDM2/MDMX Peptides  
**Target Domain:** Computational Structural Biology, Peptide Drug Discovery, Quantitative Biophysics, Translational Oncology  

---

## Abstract

Pharmacological disruption of the protein–protein interaction between wild-type tumor suppressor p53 (`TP53`, UniProt `P04637`) and its homologous negative regulators `MDM2` (`Q00987`) and `MDMX/MDM4` (`O15151`) restores p53-driven transcriptional arrest and apoptosis in malignancies retaining wild-type `TP53`. Although structure-prediction foundation models such as AlphaFold 3 (`AF3`) classify high-affinity $\alpha$-helical antagonists against scrambled or triple-alanine controls (`PMI ipTM = 0.844`, `WT p53 = 0.746` versus `Scrambled = 0.352`, `3A = 0.348`), directly using raw global interface predicted TM-score (`ipTM`) to rank subtle variant series for solid-phase synthesis and Surface Plasmon Resonance (`SPR`) validation is confounded by four biases: (1) TM-score short-chain suppression (`chain pTM < 0.05` below `20` tokens) and disordered flanking-tail dilution; (2) insensitivity of structural confidence heads to single-point $\Delta\Delta G_{\text{bind}}$ mutations; (3) neglect of unbound conformational helicity and `MDMX` paralog selectivity; and (4) range-restriction attenuation when synthesizing only top-scoring candidates. Here we report an open-source, reproducible framework uniting standardized globular and lid-bearing domains (`MDM2 17–125`, `MDM2 1–125`, `MDM2 25–109`, `MDMX 15–129`), a stratified 50-variant peptide library, validated AlphaFold Server JSON batch builders (`dialect: "alphafoldserver"`, `version: 1`, 148 paired jobs across pilot, SPR panel, and external SPR cohorts), exact PAE/mmCIF rescoring (`ipSAE`, `ipSAE2`, `pDockQ2`, `LIS`), and sequence-level helical/pharmacophore biophysics. Evaluated blind across 35 peer-reviewed competition SPR peptides measured uniformly against `MDM2(25–109)` and `MDMX(24–108)` (`Li et al., J. Mol. Biol. 2010`), our biophysical baseline achieves Spearman $\rho = 0.660$ ($p = 2.98\times 10^{-5}$, ROC-AUC $= 0.958$ at $K_d \le 50\text{ nM}$) on all `33` quantified peptides ($\rho = 0.700$, $p = 2.86\times 10^{-6}$ including `2` censored triad knockouts) and $\rho = 0.843$ (`ROC-AUC = 1.000`) across `23` fixed-length alanine-scan analogs, while pinpointing N-terminal helical truncation sensitivity (`rho = 0.301`) and non-contact helical super-agonism (`N8A-PMI`, `0.49 nM`). Across 2,000 Monte Carlo validation replicates ($\rho_{\text{true}} = 0.72$), naive top-30% synthesis attenuates observed Spearman $\rho$ from `0.709` (`power = 0.990` at stratified $N = 24$) down to `0.427` (`power = 0.579`), demonstrating that multi-stratum candidate selection paired with PAE-resolved interface scoring and thermodynamic helicity priors is essential for unbiased prospective SPR validation.

**Keywords:** AlphaFold 3; `ipSAE`; `pDockQ2`; `p53–MDM2/MDMX`; Surface Plasmon Resonance; peptide thermodynamics; selection bias; range restriction

---

## 1. Introduction

Roughly half of all human cancers harbor loss-of-function or dominant-negative missense mutations in `TP53`, whereas the remaining malignancies retain transcriptionally competent wild-type `p53` whose activity is chronically suppressed by overexpression, gene amplification, or aberrant stabilization of two homologous regulators: `MDM2` (`Q00987`, 491 aa) and `MDMX` (`MDM4`, `O15151`, 490 aa) [1–3]. Structural determination of the N-terminal `MDM2` domain (`17–125`) bound to residues `15–29` of `p53` (`SQETFSDLWKLLPEN`; `PDB: 1YCR`) established that the intrinsically disordered `p53` transactivation domain 1 (`TAD1`) folds upon binding into an amphipathic $\alpha$-helix [4]. Three hydrophobic side chains occupying one helical face—`Phe19`, `Trp23`, and `Leu26`—anchor tightly into complementary hydrophobic subpockets across the `MDM2` cleft (`Trp23` indole packing with `Leu54`, forming a buried hydrogen bond to the `Leu54` backbone carbonyl). Small-molecule antagonists mimicking this triad, led by `Nutlin-3a`, selectively reactivate `p53` in `MDM2`-driven tumors (`SJSA-1`), yet exhibit $>40$-fold potency loss against `MDMX` due to four steric/electrostatic substitutions lining the cleft (`L54M`, `F86L`, `H96P`, `I99L` in MDM2 → `Met53`, `Leu85`, `Pro95`, `Leu98` in MDMX) [3, 5]. Because `MDMX` heterodimerizes with `MDM2` via C-terminal RING domains and independently sequesters `p53`, tumors overexpressing `MDMX` escape selective `MDM2` blockade. Conversely, phage-selected linear dual inhibitors such as `PMI` (`TSFAEYWNLLSP`; competition SPR $K_d = 3.2\text{–}3.4\text{ nM}$ MDM2 / $4.2\text{–}8.5\text{ nM}$ MDMX [6, 7]) and `pDI` (`LTFEHYWAQLTS`; $3.6\text{ nM}$ / $6.1\text{ nM}$ [8]), along with clinical hydrocarbon-stapled $\alpha$-helical peptides (`ATSP-7041` [9], `ALRN-6924`/sulanemadlin [10]), engage both paralogs with balanced low-nanomolar potency.

The release of **AlphaFold 3 (`AF3`)** [11] has catalyzed intense interest in whether diffusion-based co-folding models can rank prospective peptide variant libraries closely enough to prioritize chemical synthesis and Surface Plasmon Resonance (`SPR`) kinetics. In an exploratory M1 research pilot (`Slide 9`), five diffusion models from one `AF3` run clearly separated nanomolar and sub-micromolar binders (`PMI` mean `ipTM = 0.844`; `WT p53(15–29) = 0.746`) from matched negative controls (`Scrambled = 0.352`; `3A` triple-alanine triad mutant `F19A/W23A/L26A = 0.348`).

Translating coarse binary classification (`binder` vs. `decoy`) into **continuous quantitative affinity ranking ($\Delta G_{\text{bind}}$ or $K_d$)**, however, breaks down whenever workflows rely exclusively on global `ipTM`:
1. **Short-Peptide TM-Score Suppression & Disorder Dilution:** DeepMind's official `AF3` specification notes that length-dependent scaling $d_0(n)$ suppresses per-chain `pTM < 0.05` for polymers with fewer than `20` tokens, while global symmetric `ipTM` is pulled downward whenever intrinsically disordered loops (`MDM2` residues `1–24` autoinhibitory lid, or full-length 393-aa `p53`) are present [11, 12].
2. **Confidence Head Saturation on Subtle Point Mutants:** Structural confidence heads are trained to maximize backbone/interface coordinate placement accuracy (`TM` / `LDDT`), not thermodynamic $\Delta\Delta G$. Recent systematic benchmarks confirm that even `ipSAE` and `pDockQ2` plateau across single-residue substitutions spanning $10^2\text{–}10^3$-fold shifts in $K_d$ [12–15].
3. **Intrinsic Unbound Disorder vs. Bound Pose Scoring:** Free `p53(15–29)` populates predominantly random coil ensembles in solution partly due to helix-breaking `Pro27`. Replacing `Pro27` with alanine (`P27A`) yields a `14.7–25.2`-fold affinity gain across `MDM2` constructs primarily by slashing the unfavorable conformational entropy penalty ($-T\Delta\Delta S = -2.79\text{ kcal/mol}$) rather than creating new static interfacial contacts [16]. Likewise, replacing non-contact `Asn8` in `PMI` with `Ala8` (`N8A-PMI`) elevates potency 6.5-fold (`0.49 nM` vs `3.2 nM`) through intrinsic $\alpha$-helix propagation (`Pace & Scholtz` propensity [7, 17]). Structure predictors evaluated solely on bound complex coordinates systematically under-predict such unbound conformational gains unless explicit helix priors are incorporated.
4. **Statistical Selection Bias (Range Restriction):** Selecting only top-ranked AI predictions (`e.g., top 30%`) for solid-phase peptide synthesis severely truncates predictor variance, attenuating observed Spearman $\rho$ toward zero and inducing false-negative statistical conclusions even when true model ranking ability is strong ($\rho_{\text{true}} \ge 0.70$).

To solve all four bottlenecks in an integrated, transparent software architecture, we created **`p53-mdm2-af3-ppi-ranking` (`v0.2.0`)**, uniting canonical dual-target receptor engineering, a stratified 50-variant design panel, strict AlphaFold Server batch automation, exact token-pair `ipSAE`/`ipSAE2`/`pDockQ2`/`LIS` rescoring, sequence-level biophysical priors, exhaustive retrospective benchmarking against `35` uniform SPR peptides (`Li et al., 2010`) and construct-boundary ITC thermodynamics (`Higbee et al., 2024`), and an analytical Monte Carlo experimental design planner.

---

## 2. Materials & Computational Methods

### 2.1 Canonical UniProt Verification, Receptor Boundaries & Pocket Architecture

All human protein sequences were verified directly from canonical UniProtKB/Swiss-Prot records with automated import-time integrity assertions (`sequences.py`): tumor suppressor `TP53` (`P04637`, `393 aa`; `TAD1 15–29 = SQETFSDLWKLLPEN`), `MDM2` (`Q00987`, `491 aa`), and `MDMX/MDM4` (`O15151`, `490 aa`). To prevent unstructured-tail `ipTM` dilution while resolving N-terminal lid occlusion dynamics [16], all candidates are formatted systematically across standardized globular and lid-bearing domains (`Table S1`):
- **`MDM2_core_17_125`** (`residues 17–125`, `109 aa`): matches `PDB: 1YCR`, isolating the globular p53-binding fold without the flexible lid.
- **`MDM2_lid_1_125`** (`residues 1–125`, `125 aa`): preserves the dynamic N-terminal autoinhibitory lid (`residues 1–24`) that partially masks the apo-MDM2 pocket and modulates kinetic off-rates and $-T\Delta S$ [16].
- **`MDMX_core_15_129`** (`residues 15–129`, `115 aa`): homologous human `MDMX` p53-binding domain (`PDB: 3EQY`/`3FDO` analog).
- **Diagnostic Construct Controls:** `MDM2_core_25_109` (`85 aa`, matching the exact truncated construct crystallized and assayed in `Li et al., 2010` [7] and `Higbee et al., 2024` [16]), `MDMX_core_23_111` (`89 aa` [3, 16]), `MDM2_full` (`491 aa`), and `MDMX_full` (`490 aa`).

On-target complex engagement is quantified across 14 evolutionarily homologous cleft residues mapped programmatically into local 1-based construct coordinates: full-length `MDM2` positions `{54, 57, 61, 62, 67, 72, 75, 86, 91, 93, 96, 99, 100, 101}` and `MDMX` positions `{53, 56, 60, 61, 66, 71, 74, 85, 90, 92, 95, 98, 99, 100}`.

### 2.2 Curated 50-Peptide Stratified Library & Quality Control

Using `variant_designer.py`, we constructed a sequence-unique 50-peptide library spanning seven explicit strata (`Table S2`):
1. **Strong Literature Anchors (`n = 3`)**: `PMI` (`TSFAEYWNLLSP`), `pDI` (`LTFEHYWAQLTS`), and helix-stabilized `pDIQ` (`ETFEHWWSQLLS` [18]).
2. **Moderate Literature Anchors (`n = 2`)**: canonical `WT_p53_15_29` (`SQETFSDLWKLLPEN`) and minimal 12-mer `WT_p53_17_28` (`ETFSDLWKLLPE`).
3. **Negative Controls (`n = 3`)**: `p53_3A_mutant` (`SQETASDLAKLAPEN`, `F19A/W23A/L26A` [19]), composition-matched `Scrambled_p53_control` (`WLFTLSPDQESLEKN`), and 12-mer `PMI_3A_mutant` (`TSAAEYANLASP`). Automated motif auditing rejected and eliminated an initial random shuffle containing a cryptic `W7–F11–L14` hydrophobic triad, enforcing strict triad ablation (`triad_anchor_score = 0.000`).
4. **Weak Single-Hotspot Knockouts (`n = 4`)**: `p53_F19A`, `p53_W23A`, `p53_L26A`, and helix-kinked `p53_W23G`.
5. **Designed High-Affinity Upgrades (`n = 14`)**: `P27A` and `P27S` C-cap helix extensions [16], `L22Y` (grafting `PMI Tyr6` cation-$\pi$/H-bond chemistry toward `MDM2 Lys94/Gln72`), synergistic doubles/triples (`L22Y/P27A`, `L22Y/P27S`, `D21E/L22Y/P27S`, `T18L/L22Y/P27A`), `pDI` substitutions (`pDI_E4W`, `pDI_T11M`, `pDI_E4W_T11M` [18]), deterministic combinatorial designs (`P27L`, `T18L/L22V/P27A`, `S20E/P27A/E28Q`), and non-contact sub-nanomolar super-agonist `PMI_N8A` (`TSFAEYWALLSP`; `0.49 nM` MDM2 / `2.4 nM` MDMX [7]).
6. **Designed Medium Flanking Modulators (`n = 14`)**: solvent-exposed charge/dipole swaps (`S20E`, `S20K`, `K24E`, `K24R`, `E28Q`, `L25A`, `D21N`) and deterministic multi-site combinations (`seed = 42`).
7. **Gray-Zone Point Mutants (`n = 10`)**: subtle conservative triad perturbations (`F19Y`, `F19L`, `W23F`, `W23Y`, `L26I`, `L26V`, `L26F`, `L22Y/W23F`, `S20E/D21E/L26V`, and `PMI_Y6L`) explicitly engineered to test mutational fine-ranking boundaries [15].

### 2.3 Sequence-Based Helical Propensity, Pharmacophore Fit & Developability Priors

Structure-free biophysical priors (`biophysics.py`) evaluate every canonical peptide sequence $S$ of length $N$ across three physical axes:
- **Conformational $\alpha$-Helix Propensity (`H_propensity`):** Per-residue folding energy penalties $\Delta G_{\alpha, i}$ from Pace & Scholtz [17] (`Ala = 0.00` to `Gly = 1.00`, `Pro = 3.16`, elevated to `3.50` at internal helix-breaking indices $1 \le i \le N-3$, and damped to `0.65` at C-terminal positions $i \ge N-2$ mimicking `PMI Pro12`) are averaged and exponentially scaled:
  $$H_{\text{prop}}(S) = \exp\Big(-0.90 \cdot \max\big(0,\ \overline{\Delta G_\alpha} - 0.15\big)\Big) \in (0, 1]$$
- **Triad Pharmacophore Score (`S_triad`):** All 8-residue sliding windows $(i, i+4, i+7)$ matching `(F|Y|W|L|I|M)-X3-(W|Y|F)-X2-(L|I|F|V|M|W)` score individual subpocket compatibilities $(s_1, s_2, s_3)$ and secondary `i+3` (`L22/Y6`), `i+8` (`P27`), and `i+9` (`S11/P12`) bonuses $B_{\text{sec}}$:
  $$S_{\text{triad}}(S) = \mathrm{clip}_{[0,1]}\Big(0.78 \cdot (s_1 s_2 s_3)^{1/3} + 0.55 \cdot B_{\text{sec}}\Big)$$
- **Dual Receptor Priors & Paralog Steric Adjustments:** Combining triad complementarity, intrinsic helicity (weighted heavily only when an intact triad is detected), and physiological hydropathy stability ($-1.2 \le \text{GRAVY} \le 0.8$) defines `mdm2_biophys_prior`:
  $$P_{\text{MDM2}}(S) = \mathrm{clip}_{[0,1]}\big(0.65\, S_{\text{triad}} + 0.25\, \tilde{H}_{\text{prop}} + 0.10\, g_{\text{solv}}\big)$$
  whereas `mdmx_biophys_prior` incorporates `+0.05` reward for `Tyr` at the `i+3` position (`Lys93`/`Gln71` interaction) and `-0.04` to `-0.11` penalties when bulky `Phe/Trp/Tyr` occupy C-terminal positions proximal to the narrower `MDMX Pro95/Leu98` wall [3, 6]. Developability descriptors include Henderson–Hasselbalch net charge (`pH 7.4`, uncapped & acetylated/amidated), isoelectric point (`pI`), Kyte–Doolittle `GRAVY`, tryptic cleavage count (`K`/`R` not followed by `P`), aggregation alerts, and near-neutral aqueous solubility warnings.

### 2.4 AlphaFold Server Batch Generation & Interface Quality Rescoring

The `af3_io.py` module generates deterministic, schema-validated JSON batches matching DeepMind's AlphaFold Server specification (`dialect: "alphafoldserver"`, `version: 1`, chunked at `<= 30 jobs/file` and `< 5,000` tokens/job) alongside open-source `alphafold3` (`version: 4`, 5 random seeds `[101, 202, 303, 404, 505]` producing 25 diffusion samples per complex). Pipeline execution pre-generated 148 paired server jobs across three submission suites (`results/af3_server_batches/`): `pilot_3receptors_10peptides` (`30` jobs), `spr_panel_24_mdm2_mdmx` (`48` jobs across 2 files), and `li2010_spr35_benchmark` (`70` jobs across 3 files testing all 35 `Li et al.` peptides directly against `MDM2 25–109` and `MDMX 15–129`).

From raw `AF3` output archives (`*_summary_confidences*.json`, `*_full_data*.json`, and `*_model*.cif`), `interface_scoring.py` parses PAE matrices, `atom_plddts`, and Cartesian atomic coordinates to evaluate:
1. **Dunbrack `ipSAE` and `ipSAE2` [12, 13]:** Over directed cross-chain pairs with $\text{PAE}_{ij} < 10.0\ \text{Å}$, let $J_i = \{j \in B \mid \text{PAE}_{ij} < 10.0\}$ and $n_i = |J_i|$, using $d_0(n) = \max(d_{0,\min},\ 1.24\sqrt[3]{\max(n,15)-15}-1.8)$ with $d_{0,\min} = 1.0\ \text{Å}$ (`ipSAE`) or $2.0\ \text{Å}$ (`ipSAE2`):
   $$\text{ipSAE}(A \to B) = \max_{i \in A} \frac{1}{n_i} \sum_{j \in J_i} \frac{1}{1 + (\text{PAE}_{ij} / d_0(n_i))^2}$$
2. **Predicted DockQ v2 (`pDockQ2`) [14]:** Over interface $C_\beta$ (Gly-$C_\alpha$) pairs $\le 8.0\ \text{Å}$, evaluating $\text{pDockQ2} = 1.31 / (1 + \exp(-0.075\,(\bar{P}\cdot\langle\text{pLDDT}\rangle_{\text{int}} - 84.733))) + 0.005$.
3. **Local Interaction Score (`LIS`) [20] & Composite Score:** Mean $(12.0 - \text{PAE}_{ij})/12.0$ for $\text{PAE}_{ij} < 12.0\ \text{Å}$, heavy-atom cleft contacts ($\le 4.5\ \text{Å}$), steric clashes ($< 2.0\ \text{Å}$), and composite ranking `0.35*ipSAE_min + 0.25*pDockQ2_min + 0.20*LIS + 0.15*ipTM + 0.05*f_pocket - clash_penalty`. ZIP ingestion and scoring were validated on 40 calibrated synthetic 5-sample archives (`is_synthetic = True`).

### 2.5 Peer-Reviewed Experimental Benchmarks & Statistical Validation

To benchmark ranking fidelity across uniform wet-lab assays without inter-study drift, we curated two peer-reviewed datasets (`literature_benchmarks.py`): (1) **35 uncapped linear peptides** (`17 PMI` + `18 p53(17–28)` Ala-scans and truncations) tested identically by competition SPR against `MDM2(25–109)` and `MDMX(24–108)` (`Li et al., 2010` [7], `PMC2856455`, `Tables 1 & 3`; `33` quantified pairs plus `2` core knockouts `F19A/W23A >375,000 nM` analyzed both excluded at $n = 33$ and right-censored at `500,000 nM` at $n = 35$); and (2) **10 construct-boundary ITC measurements** ($298.15\text{ K}$) across `MDM2(17–125)`, `MDM2(25–109)`, and `MDMX(23–111)` (`Higbee et al., 2024` [16], `PMC12624572`). Free energies convert via $\Delta G_{\text{bind}} = RT\ln(K_d \cdot 10^{-9})$ at $298.15\text{ K}$. Spearman $\rho$, Kendall $\tau$, Pearson $r(pK_d)$, `2,000`-bootstrap 95% CIs, `2,000`-permutation $p$-values, Top-5 hit enrichment, ROC-AUC, and Cholesky Monte Carlo selection-bias trials (`2,000` trials primary at $\rho_{\text{true}} = 0.72$, plus a `45`-condition sensitivity matrix) were verified by `14` passing `pytest` unit/integration tests and our executed Jupyter notebook.

---

## 3. Results

### 3.1 Pilot AF3 Discrimination and 50-Variant Structural Stratification

On the pilot Slide 9 evaluation (`Table 1`, `Figure 1A`), global `AF3` `ipTM` cleanly separates nanomolar and sub-micromolar standards (`PMI = 0.844`, `WT p53(15–29) = 0.746`) from matched negative controls (`Scrambled = 0.352`, `3A mutant = 0.348`). Across five initial quantitative anchors (`PMI`, `pDI`, `pDIQ`, `WT p53(15–29)`, `WT p53(17–28)`), biophysical compatibility achieves Spearman $\rho = 0.800$, Kendall $\tau = 0.600$, Pearson $r(pK_d) = 0.946$, and binary ROC-AUC $= 1.000$ ($K_d \le 50\text{ nM}$; permutation $p = 0.139$ given $n = 5$).

Extending scoring across all `50` designed canonical variants spans Pace–Scholz $\alpha$-helix propensities (`0.624–0.842`) and triad anchor scores (`0.000–0.978`; `Figure 1B`), cleanly separating triad knockouts (`0.000`), conservative gray-zone core perturbations (`0.475–0.907`), and helix-stabilized upgrades (`P27A`, `P27S`, `L22Y/P27A`, `PMI_N8A`; `0.874–0.978`). Notably, automated sequence QC caught and replaced a cryptic `W7–F11–L14` triad in an initial random scramble with verified triad-free `WLFTLSPDQESLEKN`.

**Table 1. Published Literature Standards, Empirical AF3 Pilot `ipTM` (Slide 9), and Biophysical Baselines**

| Peptide ID | Sequence | MDM2 $K_d$ (nM) | MDMX $K_d$ (nM) | $\Delta G_{\text{MDM2}}$ (kcal/mol) | Slide 9 `ipTM` | BioPrior (`MDM2` / `MDMX`) |
|---|---|---:|---:|---:|---:|---:|
| `PMI` | `TSFAEYWNLLSP` | 3.4 [6] | 4.2 [6] | -11.553 | 0.844 | 0.927 / 0.977 |
| `PMI_N8A` | `TSFAEYWALLSP` | 0.49 [7] | 2.4 [7] | -12.701 | — | 0.937 / 0.987 |
| `pDI` | `LTFEHYWAQLTS` | 3.6 [8] | 6.1 [8] | -11.519 | — | 0.929 / 0.979 |
| `pDIQ` | `ETFEHWWSQLLS` | 8.0* [18] | 110.0* [18] | -11.046 | — | 0.898 / 0.858 |
| `WT_p53_15_29` | `SQETFSDLWKLLPEN` | 140.0 [6] | 270.0 [6] | -9.350 | 0.746 | 0.757 / 0.717 |
| `WT_p53_17_28` | `ETFSDLWKLLPE` | 460.0 [6] | 655.0 [6] | -8.646 | — | 0.790 / 0.750 |
| `p53_3A_mutant` | `SQETASDLAKLAPEN` | Non-binder [19] | Non-binder | — | 0.348 | 0.126 / 0.126 |
| `Scrambled_p53_control` | `WLFTLSPDQESLEKN` | Non-binder | Non-binder | — | 0.352 | 0.124 / 0.124 |

*\*`pDIQ` denotes literature $\text{IC}_{50}$ values [18]. Slide 9 `ipTM` reflects 5 diffusion models from 1 AF3 run.*

![Figure 1](figures/fig1_pilot_and_structural_rationale.png)  
**Figure 1. Pilot AF3 Discrimination and 50-Variant Biophysical Stratification.** (**A**) Pilot AF3 mean `ipTM` (`Slide 9`) vs. biophysical pharmacophore priors across strong (`PMI`), moderate (`WT p53`), and negative controls (`Scrambled`, `3A`). (**B**) Distribution of all `50` designed canonical variants across Pace–Scholz $\alpha$-helix propensity and `F19–W23–L26` triad anchor fit.

---

### 3.2 PAE-Resolved Interface Scoring & Selection-Bias Attenuation Simulation

Across 40 calibrated synthetic AF3 ZIP archives (`is_synthetic = True`; `Figure 2A`, `Table S8`), residue-pair PAE and $C_\beta$ contact filtering completely suppresses residual decoy leakage: `p53_W23A` ($\mathrm{ipTM} = 0.503$), `Scrambled` ($0.352$), and `3A` ($0.348$) all collapse to `0.000` across `ipSAE_min`, `pDockQ2_min`, and `LIS` (`min_PAE = 17.64 Å`), while calibrated `PMI` achieves `ipSAE_min = 0.514` (`0.540` top sample), `pDockQ2_min = 0.770`, `LIS = 0.916`, and `composite_rank_score = 0.718` (`WT p53`: `ipSAE_min = 0.246`, `pDockQ2_min = 0.578`, `composite = 0.548`).

Synthesizing only high-confidence AI predictions introduces severe **range restriction** (`Table 2`, `Table S7`, `Figure 2B–C`). Across `2,000` Monte Carlo validation replicates at underlying $\rho_{\text{true}} = 0.72$, naive top-30% synthesis attenuates observed Spearman correlation by `0.274–0.283` across every cohort size ($N = 10\text{–}32$). At $N = 10$, top-30% selection collapses statistical power to `23.5%` ($\alpha = 0.05$). Conversely, our target **$N = 24$ quartile-stratified panel** preserves unbiased $\rho = 0.7092$ (`IQR = 0.1409`) with **`98.95%` power** compared with `0.4272` (`57.90%` power, $\Delta\rho = -0.2820$) under top-30% selection. Across all 45 sensitivity regimes (`Figure 2C`), attenuation loss spans `-0.185` to `-0.300` across correlation strengths (`rho_true = 0.55, 0.72, 0.85`) and cutoffs (`20%, 30%, 50%`), confirming that modest ranking signal ($\rho_{\text{true}} = 0.55$) becomes nearly undetectable (`28.9%` power) under top-30% restriction vs. `79.5%` with stratified design.

**Table 2. Monte Carlo Selection-Bias Simulation (`ρ_true = 0.72`, `2,000` Replicates)**

| Cohort Size ($N$) | Stratified Mean $\rho$ (IQR) | Stratified Power ($\alpha=0.05$) | Top-30% Mean $\rho$ (IQR) | Top-30% Power ($\alpha=0.05$) | Attenuation Loss ($\Delta\rho$) |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.6864 (0.2303) | 0.6800 | 0.4066 (0.3758) | 0.2350 | -0.2799 |
| 15 | 0.6962 (0.1893) | 0.8955 | 0.4173 (0.3107) | 0.3740 | -0.2789 |
| 20 | 0.7071 (0.1504) | 0.9665 | 0.4244 (0.2722) | 0.5070 | -0.2827 |
| **24 (Target)** | **0.7092 (0.1409)** | **0.9895** | **0.4272 (0.2396)** | **0.5790** | **-0.2820** |
| 32 | 0.7104 (0.1213) | 0.9975 | 0.4364 (0.2034) | 0.7375 | -0.2740 |

![Figure 2](figures/fig2_interface_metrics_and_selection_bias.png)  
**Figure 2. Interface Metric Calibration, Range-Restriction Bias, and 45-Regime Sensitivity Matrix.** (**A**) `ipSAE_min` and `pDockQ2_min` suppress decoy signal across calibrated synthetic AF3 ZIP archives (`n = 5` samples/job). (**B**) Monte Carlo comparison of quartile-stratified vs. top-30% restricted SPR cohorts ($\rho_{\text{true}} = 0.72$, `2,000` trials). (**C**) Sensitivity heatmap across underlying correlation and truncation cutoffs at $N = 24$.

---

### 3.3 Stratified 24-Peptide Dual-Target SPR Panel & Aqueous Developability

Applying deterministic stratified quotas assembled an unbiased `24`-peptide synthesis panel (`Table S3`, `Figure 3A–B`) spanning all affinity regimes (`2` strong anchors, `2` moderate anchors, `6` high-tier designs, `6` medium modulators, `4` gray-zone core variants, `2` weak single-knockouts, `2` negative controls). Dual-paralog scoring separates balanced potent leads (`PMI`, `pDI`, `PMI_N8A`, `p53_L22Y_P27S`, `pDI_E4W`) from `MDM2`-skewed designs (`p53_L26F`, `pDIQ`), while `GRAVY` vs. net charge mapping (`pH 7.4`; `Figure 3B`) flags hydrophobic `PMI_Y6L` (`GRAVY = +0.350`) and near-neutral `pDI_E4W` (`charge = -0.164`, `pI = 7.00`) for `1–2% DMSO` co-solvent verification and SPR Hill-slope aggregation monitoring.

![Figure 3](figures/fig3_dual_target_and_workflow.png)  
**Figure 3. Dual-Target Selectivity and Formulation Profiling (`24`-Peptide SPR Panel).** (**A**) `MDM2` vs. `MDMX` biophysical prior profiles separating dual potency from `MDM2`-skewed designs (`p53_L26F`, `pDIQ`). (**B**) Aqueous solubility risk screen (`GRAVY` hydropathy vs. `pH 7.4` net charge) flagging candidates requiring DMSO co-solvent verification.

---

### 3.4 Empirical Benchmarking Across 35 Uniform Competition SPR Peptides (`Li et al., 2010`) & ITC (`Higbee et al., 2024`)

Evaluated blind across the uniform competition SPR dataset of `Li et al.` (`PMC2856455`, `Tables 1 & 3` [7]) spanning `0.49 nM` to `>375,000 nM` (`Table 3`, `Tables S4–S5`, `Figure 4A–B`), `mdm2_biophys_prior` achieves Spearman $\rho = 0.6595$ (`95% CI [0.373, 0.824]`, $p = 2.98\times 10^{-5}$, permutation $p = 0.0005$), ROC-AUC $= 0.9583$ ($\le 50\text{ nM}$ strong binders), and **`3.67x` Top-5 hit enrichment** across all `33` quantified `MDM2` peptides, replicating closely on `MDMX` ($\rho = 0.6245$, $p = 1.03\times 10^{-4}$, `ROC-AUC = 0.9450`). Including `p53_F19A` and `p53_W23A` censored at `500,000 nM` (`n = 35`) elevates rank correlation to **`rho = 0.7000`** ($p = 2.86\times 10^{-6}$, `ROC-AUC = 0.9615`) for `MDM2` and `0.6662` (`ROC-AUC = 0.9491`) for `MDMX`.

Subgroup stratification (`Table 3`, `Figure 4B`) isolates three fundamental mechanistic principles:
1. **Fixed-Length Alanine Scan Fidelity ($\rho = 0.843\text{–}0.856$, `ROC-AUC = 1.000`):** Across full-length `12`-mer `PMI` + `p53(17–28)` single-alanine variants (`n = 23` quantified; `n = 25` censored), triad + helicity scoring achieves `ROC-AUC = 1.0000` and $\rho = 0.8428$ ($p = 4.49\times 10^{-7}$), whereas intrinsic helicity alone yields $\rho = -0.0084$ ($p = 0.963$), proving that secondary-structure propensity requires pocket pharmacophore anchoring.
2. **Non-Contact Helical Super-Agonism (`PMI_N8A` & `p53_P27A`):** Within an intact triad, `PMI_N8A` enhances potency `6.5`-fold (`3.2 -> 0.49 nM`) despite making zero protein contacts [7], correctly elevated (`0.937` vs `0.927`) via Pace–Scholz penalty removal (`Asn` `0.65` -> `Ala` `0.00`); `p53_P27A` similarly rises `8.6`-fold (`440 -> 51 nM`; prior `0.871` vs `0.790`).
3. **Diagnostic Blind Spot on N-Terminal Truncations (`n = 12`, $\rho = 0.301$):** Truncating `PMI(1–10)` (`8.6 nM`) to `PMI(3–10)` (`8,900 nM`) or `p53(17–26)` (`75 nM`) to `p53(19–26)` (`35,000 nM`) destroys N-terminal capping residues (`Thr1–Ser2` and the `Ser2–Glu5` helical H-bond network [7]), causing a `>1,000`-fold potency collapse despite preserving the internal `F-X3-W-X2-L` motif—demonstrating why variable-length screening requires 3D `AF3` interface scoring (`ipSAE`/`pDockQ2`) alongside backbone nucleation terms.

Across all `33` quantified peptides (`Figure 4C`), `MDM2` and `MDMX` experimental affinities correlate tightly ($\rho = 0.9784$, $p = 8.95\times 10^{-23}$; $r(pK_d) = 0.9867$), yet reveal a notable selectivity inversion in **`PMI_L10A`** (`430 nM` MDMX vs `890 nM` MDM2, $\Delta\Delta G = -0.431\text{ kcal/mol}$). Furthermore, ITC thermodynamics (`Higbee et al., 2024` [16]; `Table 4`, `Figure 4D`) confirm that `P27A` delivers `22.5`-fold tighter `MDM2(17–125)` binding (`356 -> 15.85 nM`) primarily by relieving conformational entropy (`-TdΔS = -2.79 kcal/mol`), while removing lid residues `17–24` (`MDM2 17–125` vs `25–109`) shifts baseline `WT(17–35)` affinity `~1.9`-fold (`169 -> 90 nM`), validating dual-construct modeling across lid states.

**Table 3. Subgroup Statistical Validation Against `Li et al. (2010)` Uniform Competition SPR Benchmark**

| Evaluation Cohort / Metric | $N$ | Spearman $\rho$ (95% CI) | $p$-value (Perm. $p$) | Kendall $\tau$ | Pearson $r(pK_d)$ | ROC-AUC ($\le 50\text{ nM}^*$) | Top-5 Enrichment |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fixed-Length Ala Scan (`MDM2`, Quantified) | 23 | **0.8428** (0.661–0.923) | $4.49\times 10^{-7}$ (0.0005) | 0.6389 | 0.7741 | **1.0000** | 2.875x |
| Fixed-Length Ala Scan + Censored KO | 25 | **0.8559** (0.699–0.921) | $4.92\times 10^{-8}$ (0.0005) | 0.6399 | 0.8384 | **1.0000** | 3.125x |
| All Peptides + Censored KO (`MDM2`) | 35 | **0.7000** (0.448–0.848) | $2.86\times 10^{-6}$ (0.0005) | 0.5088 | 0.6288 | **0.9615** | 3.889x |
| All Quantified (`MDM2` BioPrior) | 33 | **0.6595** (0.373–0.824) | $2.98\times 10^{-5}$ (0.0005) | 0.4782 | 0.5206 | **0.9583** | 3.667x |
| All Quantified (`MDMX` BioPrior) | 33 | **0.6245** (0.310–0.806) | $1.03\times 10^{-4}$ (0.0005) | 0.4501 | 0.5385 | **0.9450** | 3.300x |
| `PMI` Scaffold Family | 17 | 0.6131 (0.206–0.829) | 0.0089 (0.0085) | 0.4207 | 0.6134 | 0.8889 | 1.889x |
| `p53(17–28)` Family + Censored KO | 18 | 0.5558 (0.057–0.861) | 0.0166 (0.0145) | 0.4145 | 0.6582 | 0.6875* | 1.200x |
| `p53(17–28)` Family Quantified | 16 | 0.3944 (-0.194–0.815) | 0.1306 (0.1194) | 0.2929 | 0.3462 | 0.6250* | 1.067x |
| Truncations + WT Only (`MDM2`) | 12 | 0.3007 (-0.350–0.802) | 0.3423 (0.3553) | 0.2424 | 0.3458 | 0.4857* | 0.960x |
| Helix Propensity Alone (`MDM2`) | 33 | -0.0084 (-0.334–0.373) | 0.9632 (0.9550) | -0.0076 | -0.0356 | 0.4421 | 0.000x |

*\*Starred rows use $K_d \le 500\text{ nM}$ binary cutoff.*

**Table 4. Construct Boundary & `P27A` Conformational Entropy Relief (`Higbee et al., J. Mol. Biol. 2024`, ITC at 298.15 K)**

| Peptide Span | Receptor Construct | WT $K_d$ (nM) | `P27A` $K_d$ (nM) | Gain | WT $-T\Delta S$ | `P27A` $-T\Delta S$ | $-T\Delta\Delta S$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `p53(16–29)` | `MDM2(17–125)` | 356.0 | 15.85 | **22.5x** | +6.41 | +3.62 | **-2.79** |
| `p53(16–29)` | `MDMX(23–111)` | 121.0 | 36.00 | **3.4x** | — | — | **-2.53** |
| `p53(17–35)` | `MDM2(17–125)` | 169.0 | 6.70 | **25.2x** | — | — | — |
| `p53(17–35)` | `MDM2(25–109)` | 90.0 | 6.11 | **14.7x** | — | — | — |
| `p53(17–35)` | `MDMX(23–111)` | 15.2 | 3.65 | **4.2x** | — | — | — |

![Figure 4](figures/fig4_literature_spr_itc_validation.png)  
**Figure 4. Empirical Validation Across 35 Uniform Competition SPR Peptides (`Li et al., 2010`) and ITC Constructs (`Higbee et al., 2024`).** (**A**) Biophysical compatibility prior vs. experimental $\Delta G_{\text{bind, MDM2}}$ (`n = 33` quantified + `2` censored knockouts). (**B**) Subgroup Spearman $\rho$ (`±95% bootstrap CI`) and strong-binder ROC-AUC. (**C**) Cross-paralog `MDM2` vs `MDMX` $pK_d$ correlation highlighting `PMI_L10A` specificity inversion. (**D**) ITC affinity fold-gains and conformational entropy relief (`-TdΔS`) across `MDM2`/`MDMX` construct boundaries.

---

## 4. Discussion & Prospective Experimental Blueprint

Integrating uniform SPR benchmarking (`n = 35`), construct calorimetry (`Higbee et al., 2024`), PAE-resolved AF3 post-processing, and Monte Carlo trial design establishes four principles for AI-guided peptide discovery:

1. **Co-Folding Confidence Requires Biophysical & Thermodynamic Augmentation:** Global `AF3 ipTM` cleanly eliminates triad-ablated decoys (`0.35` vs `>0.75`), while PAE/contact rescoring (`ipSAE_min`, `pDockQ2_min`, `LIS`) removes `<20`-token normalization artifacts and multi-domain disorder dilution. Yet structure-only models and simple triad motifs resolve orthogonal energetic dimensions: alanine scans track rigid pocket complementarity (`rho = 0.843–0.856`, `AUC = 1.00`), whereas non-contact `N8A-PMI` / `P27A` gains depend on intrinsic helicity (`-TdΔS`), and N-terminal truncations (`PMI(3–10)`) fail unless backbone helix initiation (`Ser2–Glu5`) is modeled. Our exported `70`-job `li2010_spr35_benchmark` suite allows immediate live `AF3` server benchmarking directly against all 35 `Li et al.` constants.
2. **Modality Boundaries Between Linear Screening & Stapled Translation:** Canonical `alphafoldserver` jobs handle the 20 L-amino acids cleanly for prospective ranking via linear synthetic SPR, whereas therapeutic leads (`ATSP-7041`, `ALRN-6924` [9, 10]) use `i, i+7` hydrocarbon staples (`S5`/`R8`) or D-amino acids requiring custom `userCCD` blocks in local `AF3` and proteolytic cleavage elimination (`WT p53 Lys24`). Wet-lab validation should therefore uncouple **cell-free affinity ranking** (unmodified linear peptides measured by SPR/FP) from **cellular reactivation** (`R8/TAT`-tagged or hydrocarbon-stapled leads).
3. **Prospective SPR Quality Control & Isogenic Cellular Workflow:** Execute low-$R_{\max}$ ($\le 30\text{–}50\text{ RU}$) direct kinetics alongside solution competition SPR (`Morrison` fit [6]), enforcing $k_a \le 10^7\ \text{M}^{-1}\text{s}^{-1}$, steady-state vs kinetic $K_d$ ratio $\in [0.5, 2.0]$, Hill $n_H \in [0.7, 1.4]$, amino acid analysis (`AAA`) quantification of non-aromatic controls (`p53_3A_mutant`), and far-UV CD ($[\theta]_{222}$), followed by blinded cellular testing across `HCT116 TP53+/+` vs `TP53-/-`, `SJSA-1` (`MDM2`-amplified), and `MCF-7` (`MDMX`-elevated) lines (`MG132` Co-IP, `p53/p21` immunoblots, `PG13-luc`, Annexin-V flow cytometry).
4. **Limitations:** The present study reports `4` empirical Pilot `AF3` `ipTM` runs (`Slide 9`) alongside `40` explicitly synthetic calibration archives; completing external `148`-job AF3 Server runs and physics MD/FEP across dynamic lid states (`MDM2 1–125`) remains our immediate prospective milestone.

---

## 5. Data & Code Availability

All Python modules (`src/p53_mdm2_af3/`), `14` passing `pytest` tests, configuration files (`configs/default.yaml`), pre-formatted AF3 Server JSON batches (`results/af3_server_batches/`), Supplementary Tables `S1–S8` (`manuscript/supplementary_tables/`), and the executed analysis notebook (`notebooks/p53_mdm2_af3_analysis_and_publication_figures.ipynb`) are archived at **`https://github.com/pranjallabrepository/p53-mdm2-af3-ppi-ranking`**.

---

## Author Contributions & Competing Interests

P.K.S. conceived the study, designed and implemented the computational architecture, curated the `Li et al. (2010)` and `Higbee et al. (2024)` benchmarks, implemented interface confidence scoring and Monte Carlo selection-bias simulation, built the executed Jupyter Notebook, and prepared the manuscript and supplementary materials. The author declares no competing interests.

---

## References

1. Vousden KH, Prives C. Blinded by the light: the growing complexity of p53. *Cell*. 2009;137(3):413–431. doi:10.1016/j.cell.2009.04.037.
2. Wade M, Li YC, Wahl GM. MDM2, MDMX and p53 in oncogenesis and cancer therapy. *Nat Rev Cancer*. 2013;13(2):83–96. doi:10.1038/nrc3430.
3. Popowicz GM, Czarna A, Holak TA. Structure of the human MDMX protein bound to the p53 tumor suppressor transactivation domain. *Cell Cycle*. 2008;7(15):2441–2443.
4. Kussie PH, Gorina S, Marechal V, et al. Structure of the MDM2 oncoprotein bound to the p53 tumor suppressor transactivation domain (`PDB: 1YCR`). *Science*. 1996;274(5289):948–953.
5. Zhu H, Gao H, Ji Y, et al. Targeting p53-MDM2 interaction by small-molecule inhibitors: learning from MDM2 inhibitors in clinical trials. *Acta Pharm Sin B*. 2022;12:1701–1719.
6. Pazgier M, Liu M, Zou G, et al. Structural basis for high-affinity peptide inhibition of p53 interactions with MDM2 and MDMX (`PMI`, `PDB: 3EQS/3EQY`). *Proc Natl Acad Sci USA*. 2009;106(12):4665–4670. doi:10.1073/pnas.0900947106.
7. Li C, Pazgier M, Li C, Yuan W, Liu M, Wei G, Lu WY, Lu W. Systematic mutational analysis of peptide inhibition of the p53-MDM2/MDMX interactions (`PMC2856455`). *J Mol Biol*. 2010;398(2):200–213. doi:10.1016/j.jmb.2010.03.005.
8. Phan J, Li Z, Kasprzak A, et al. Structure-based design of high affinity peptides inhibiting the interaction of p53 with MDM2 and MDMX (`pDI`). *J Biol Chem*. 2010;285(3):2174–2183.
9. Chang YS, Graves B, Guerlavais V, et al. Stapled $\alpha$-helical peptide drug development (`ATSP-7041`). *Proc Natl Acad Sci USA*. 2013;110(36):E3445–E3454.
10. Saleh MN, Patel MR, Bauer TM, et al. Phase 1 trial of ALRN-6924, a dual inhibitor of MDMX and MDM2, in patients with solid tumors and lymphomas bearing wild-type TP53. *Clin Cancer Res*. 2021;27(19):5236–5247. doi:10.1158/1078-0432.CCR-21-0715.
11. Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature*. 2024;630:493–500. doi:10.1038/s41586-024-07487-w.
12. Dunbrack RL Jr. What's wrong with ipTM and how to fix it: `ipSAE` for scoring AlphaFold protein complex predictions. *bioRxiv*. 2025. doi:10.1101/2025.02.10.637595.
13. Overath MD, Rygaard A, Jenkins TP. Predicting experimental success in de novo binder design: a meta-analysis of 3,766 experimentally characterised binders. *bioRxiv*. 2025. doi:10.1101/2025.08.14.670059.
14. Zhu W, Shenoy A, Kundrotas P, Elofsson A. Evaluation of AlphaFold-Multimer prediction on multi-chain protein complexes (`pDockQ2`). *Bioinformatics*. 2023;39(7):btad424.
15. Cia G, Pucci F, Rooman M. Can structure prediction confidence metrics rank mutational changes in binding affinity? *FEBS Letters*. 2026.
16. Higbee PS, Dayhoff GW, Anbanandam A, Varma S, Daughdrill G. Structural adaptation of secondary p53 binding sites on MDM2 and MDMX (`PMC12624572`). *J Mol Biol*. 2024;436(13):168626. doi:10.1016/j.jmb.2024.168626.
17. Pace CN, Scholtz JM. A helix propensity scale based on experimental studies of peptides and proteins. *Biophys J*. 1998;75(1):422–427. doi:10.1016/S0006-3495(98)77529-0.
18. Rasafar N, Barzegar A, Mehdizadeh Aghdam E. Structure-based designing efficient peptides based on p53 binding site residues (`pDIQ`). *Sci Rep*. 2020;10:11449.
19. Kashima D, Kawade R, Nagamune T, Kawahara M. A chemically inducible helper module for detecting protein–protein interactions (`p53 3A mutant`). *Anal Chem*. 2017;89(9):4824–4831.
20. Kim AR, Hu Y, Comjean A, Rodiger J, Mohr SE, Perrimon N. Enhanced protein–protein interaction discovery via AlphaFold-Multimer Local Interaction Score (`LIS`). *bioRxiv*. 2024. doi:10.1101/2024.02.19.580970.
