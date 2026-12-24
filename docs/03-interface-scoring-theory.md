# Mathematical Formulations for AlphaFold 3 Interface Confidence & Biophysical Scoring

Let a predicted multi-chain complex output by AlphaFold 3 contain receptor chain $R$ (e.g., `MDM2` or `MDMX`, length $N_R$) and peptide ligand chain $P$ (length $N_P$), with token-level Predicted Aligned Error matrix $\text{PAE} \in \mathbb{R}^{N \times N}$ ($N = N_R + N_P$, in Ångströms) and per-atom `atom_plddts` $\in [0, 100]$.

---

## 1. Length-Normalized PTM / ipTM & Short-Chain Distortion

In AlphaFold 2/3, the TM-score distance scale for $n$ residues is:

$$d_0(n) = \max\left(d_{0,\min},\ 1.24 \sqrt[3]{\max(n, 15) - 15} - 1.8\right)$$

where canonical TM-score / `ipTM` uses global complex or partner size, whereas `google-deepmind/alphafold3/docs/output.md` states:
- Global **`ipTM`** reports the average predicted TM accuracy across interfaces, and **`ranking_score`** is:
  $$\text{ranking\_score} = 0.8\,\text{ipTM} + 0.2\,\text{pTM} + 0.5\,\text{fraction\_disordered} - 100\,\text{has\_clash}$$
- When chain $P$ has $< 20$ tokens (all 12–15 aa `p53`-derived peptides), symmetric per-chain `pTM` drops to $< 0.05$ (`chain_ptm`), and asymmetric `chain_pair_iptm[P, R]` vs. `chain_pair_iptm[R, P]` diverges from disordered flanking residues on the receptor.

---

## 2. Dunbrack `ipSAE` & `ipSAE2` (Interface Predicted Aligned Error Score)

Following Dunbrack (bioRxiv 2025/2026; ProteinIQ `ipsae`), `ipSAE` eliminates non-interacting disordered residue dilution by restricting alignment scoring strictly to inter-chain residue pairs with $\text{PAE}_{ij} < c$ (default PAE cutoff $c = 10.0\ \text{Å}$ for AF3):

For directed scoring from chain $A \to B$, for every residue $i \in A$:
1. Define confident aligned partner set:
   $$J_i = \{ j \in B \mid \text{PAE}_{ij} < c \}, \qquad n_i = |J_i|$$
2. If $n_i = 0$, $\text{score}_i = 0$. Otherwise compute:
   $$\text{score}_i(A \to B) = \frac{1}{n_i} \sum_{j \in J_i} \frac{1}{1 + \left(\frac{\text{PAE}_{ij}}{d_0(n_i)}\right)^2}$$
   with floor $d_{0,\min} = 1.0\ \text{Å}$ for **`ipSAE`** and $d_{0,\min} = 2.0\ \text{Å}$ for **`ipSAE2`**.
3. The directed score is:
   $$\text{ipSAE}(A \to B) = \max_{i \in A}\ \text{score}_i(A \to B)$$
4. **Complex Summaries:**
   - $\text{ipSAE}_{\max} = \max\big(\text{ipSAE}(R \to P),\ \text{ipSAE}(P \to R)\big)$
   - $\text{ipSAE}_{\min} = \min\big(\text{ipSAE}(R \to P),\ \text{ipSAE}(P \to R)\big)$ (recommended by Overath et al., 2025; optimal binder classification F1 threshold `0.61`)
   - $\text{ipSAE}_{d_0\text{dom}}$: replaces residue-specific $n_i$ inside $d_0(\cdot)$ with the total count of unique residues across $A$ and $B$ participating in at least one inter-chain pair with $\text{PAE} < c$ (`N_dom`), stabilizing scores across very short peptides where $n_i < 15$.

---

## 3. Predicted DockQ v2 (`pDockQ2`)

Following Zhu, Shenoy, Kundrotas & Elofsson (*Bioinformatics* 39(7):btad424, 2023):
1. Identify cross-chain **interface residue pairs** $(i,j)$ ($i \in A, j \in B$) whose representative sidechain atoms ($C_\beta$, or $C_\alpha$ for Gly) lie within $d_{\text{int}} = 8.0\ \text{Å}$ in the predicted mmCIF structure.
2. Compute the chain-directed scaled PAE mean over those interface pairs ($d_0 = 10.0\ \text{Å}$):
   $$\bar{P}_A = \left\langle \frac{1}{1 + (\text{PAE}_{ij} / 10.0)^2} \right\rangle_{(i,j)\in\text{int}}$$
   and let $\langle\text{pLDDT}\rangle_{\text{int}, A}$ be the mean residue pLDDT (`0–100`) across unique interface residues of chain $A$ (or across all interface residues if joint).
3. Define:
   $$X_A = \bar{P}_A \cdot \langle\text{pLDDT}\rangle_{\text{int}, A}$$
   $$\text{pDockQ2}_A = \frac{1.31}{1 + \exp\big(-0.075\cdot(X_A - 84.733)\big)} + 0.005$$
4. If no interface contacts exist ($|\text{int}| = 0$), $\text{pDockQ2} = 0.0$. Values $\ge 0.23$ denote CAPRI-acceptable interface confidence.

---

## 4. Local Interaction Score (`LIS`)

Following Kim et al. (2024), across all cross-chain residue pairs with $\text{PAE}_{ij} < 12.0\ \text{Å}$:

$$\text{LIS}(A, B) = \frac{1}{|E_{<12}|} \sum_{(i,j)\in E_{<12}} \frac{12.0 - \text{PAE}_{ij}}{12.0}$$

or $0.0$ if $|E_{<12}| = 0$.

---

## 5. Why Structural Confidence Must Be Paired with Biophysics for Affinity Ranking

While `ipSAE_min`, `pDockQ2`, and `LIS` solve length-dilution and distinguish true pocket binders from scrambled/triple-alanine decoys, Cia et al. (*FEBS Letters*, 2026) demonstrated that deep-learning confidence heads still compress tightly related nanomolar/sub-micromolar mutants into a narrow confidence plateau. Our pipeline therefore pairs AF3 interface metrics with:
- **Triad Hydrophobic Pocket Anchor Compatibility** (`Phe19–Trp23–Leu26` motif preservation + sub-pocket stereo-electronics),
- **Unbound $\alpha$-Helical Pre-Organization Proxy** (`Pro27` kink relief, `i,i+4` intramolecular helix stabilization),
- **Peptide Developability & Solubility Metrics** (GRAVY hydropathy, pI, net charge at pH 7.4, protease cleavage alerts),
- **Interface Contact Packing & H-bond Geometry** directly computed from parsed 3D mmCIF coordinates (`F19/W23/L26` burial + key intermolecular H-bonds to `MDM2 Q72 / L54 / Y100` or `MDMX Q71 / M53 / Y99`).
