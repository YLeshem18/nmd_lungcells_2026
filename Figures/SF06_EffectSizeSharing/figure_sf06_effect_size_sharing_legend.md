**SF6 | Effect-Size Sharing at Gene and Isoform Resolution Under the Donor-Number
Control.** Pairwise sharing heatmaps computed by mashr for short-read gene-level (left) and
long-read isoform-level (right) NMD effects; each cell gives the fraction of features that
share the same sign and lie within two logFC between the two cell types (AT2, LAE, FB, MV).
Because LAE contributed four donors while AT2, FB and MV contributed three each, the
complete analysis was refit four times, each time omitting one LAE donor and its paired
DMSO and SMG1i libraries, so that every fit contained three donors per cell type; values
shown are the mean across those four refits. Sharing involving LAE is the quantity affected:
at gene level the LAE comparisons rise from 51–70% with all four donors to 61–77%, and at
isoform level from 35–72% to 42–73%, while the AT2/FB/MV trio moves little (83–90% to 87–92%
at gene level, 68–83% to 70–84% at isoform level). The lowest sharing therefore still
involves LAE at both resolutions, but the published lower bounds are donor-dependent and the
gap narrows once donor number is equalized. At gene resolution the trio minimum exceeds the
LAE maximum in the full-donor fit, in the mean, and in each of the four individual refits; at
isoform resolution it does not, because LAE–MV sharing (72.4%) already exceeds FB–MV (68.1%)
in the published fit. *Abbreviations.* NMD, nonsense-mediated decay; lfsr, local false sign
rate; logFC, log2 fold change; AT2, alveolar type 2; LAE, large airway epithelial; FB,
fibroblast; MV, microvascular endothelial.

*Notes for the authors, not part of the legend.*

- The published panel's on-image subtitle ("Same sign & within 2-fold magnitude
  (lfsr < 0.05)") has been moved into this legend. Figures carry title and axis labels only.
- This control equalizes donor COUNT, not donor COMPOSITION. Donors 001V, 027U and 029T each
  contribute six libraries (AT2 + FB + MV); each LAE donor contributes two, and the LAE donor
  set is disjoint from the other three arms'. `duplicateCorrelation` fits one consensus
  correlation across blocks of six and two, so AT2/FB/MV borrow strength across shared donors
  while LAE cannot. Omitting an LAE donor does not change that.
- `render_sf06_canonical.R --arm baseline` renders the published all-donor values in the same
  format, for a side-by-side check.
