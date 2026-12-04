# Donor-number control for cell type-specific NMD

Added for the 2026 revision, reviewer 3 item 9:

> LAE has four donors while the other cell types have three. Is the higher cell
> type-specificity in LAE a consequence of the extra donor?

The complete analysis is refit four times, each time omitting one LAE donor and its paired
DMSO and SMG1i libraries, so every fit has three donors per cell type (24 libraries). Runs at
both resolutions, because the paper reports sharing statistics at both.

## Running

```bash
# inputs come from the authoring tree; see the note on Windows below
Rscript analysis/donor_control/donor_control_sharing.R --level gene
Rscript analysis/donor_control/donor_control_sharing.R --level isoform
```

Gene level is about four minutes (25,955 features, five fits); isoform level about
twenty-five (162,800 features). Each writes
`$NMD_OUT/donor_control/donor_control_<level>.rds` and appends its headline values to the
claim table.

Inputs, via `nmd_paths()`:

| key | file |
|---|---|
| `FIGDATA` | `dge_isoform_longread_filtered_2026.3.3.rds` (isoform arm) |
| `FIGDATA` | `salmon.merged.gene_counts_length_scaled.FULL.rds` (gene arm) |
| `MASHR_SR` | `mashr_lfsr_2026.3.10.csv` — supplies the published 25,955 gene set |

**On Windows, set the overrides as repo-relative paths, not absolute ones.**
`R/load_config.R` tests for an absolute path with `grepl("^(/|~)", v)`, which no Windows path
matches, so `NMD_FIGDATA=C:/...` is treated as relative and resolved under the repository
root. `NMD_FIGDATA=../../nmd_fig_data` works. (Not fixed here — `R/load_config.R` is outside
the scope of this addition.)

## The baseline must reproduce before any leave-one-out value is used

The script refits the full-donor analysis first and asserts it against the published values,
aborting if any differ. A baseline that does not reproduce must stop the run rather than emit
deltas against a wrong reference.

| | isoform | gene |
|---|---|---|
| features tested | 162,800 | 25,955 |
| NMD susceptible, LAE / AT2 / FB / MV | 32,239 / 22,850 / 22,552 / 25,294 | 3,326 / 2,276 / 2,066 / 2,310 |
| union | 34,387 | 3,736 |
| all four cell types | 19,803 | 1,672 |
| two or three | 5,430 | 717 |
| single cell type | 9,154 | 1,347 |
| single, by cell type | 7,637 / 488 / 179 / 850 | 1,138 / 43 / 44 / 122 |

The isoform baseline additionally reproduces the published SF6 pairwise matrix to 4.4e-16.

## One parameter differs between the two pipelines

Not cosmetic — it moves the isoform-level cell type-specific count by about 17 isoforms, and
only the first value reproduces the published figures:

| | `n_random` for `estimate_null_correlation_simple` | source |
|---|---|---|
| isoform | `min(10000, nrow(bhat))` | `Isoform_Level_Quantification.Rmd` |
| gene | `min(20000, nrow(bhat))` | `NMD_shortread_dge_fullmodel_2026.5.5.Rmd` |

Supplemental Methods currently states 20,000 for both. That is correct for the gene arm and
wrong for the isoform arm.

## Method

1. **Exclusions.** `DO_ALI` and `DD_ALI` (the `DD` samples of donors 001V, 027U, 029T) are
   dropped, leaving 26 libraries. Exact equality, never a substring test: `DD` and `DD_ALI`
   are distinct arms and `grepl("DD", .)` would readmit the excluded ALI samples.
2. **Fixed feature set.** Held at the published 162,800 isoforms / 25,955 genes across all
   five fits. Re-running `filterByExpr` inside each subset would change the tested set as
   well as the donor count, and the difference could no longer be attributed to donor number.
   The cost is quantified: at isoform level 5.0–6.9% of the fixed catalogue would not pass
   expression filtering in its own subset, and two of the four subsets would *add* isoforms
   the full-donor analysis excluded, since dropping a deep library lowers the median library
   size and hence the CPM cutoff. So the fixed set is not merely conservative — it is the only
   choice that isolates the variable under test.
3. **Per fit**, identical to the primary analyses: TMM → `voom` →
   `duplicateCorrelation(block = donor)` → `lmFit(block=)` → `eBayes` → per-cell-type SMG1i
   contrasts → `eBayes` → `bhat`/`shat` = coefficients and coefficients/t → drop features with
   non-finite or non-positive SE in any cell type → `mash_1by1` strong signals at lfsr < 0.05 →
   `cov_pca(npc = min(5, ncol − 1))` + `cov_canonical` → `mash(outputlevel = 2)`. NMD
   susceptible = lfsr < 0.05 and posterior mean > 0.
4. **Recomputed per fit:** significant and NMD susceptible counts per cell type, the union,
   its partition into all-four / two-or-three / single, the per-cell-type specificity, and
   `get_pairwise_sharing(factor = 0.5, lfsr_thresh = 0.05)`.

Percentages are reported as the mean of the four per-fit percentages, not a ratio of means:
each fit is a complete analysis, and the question is what a three-donor LAE design yields.

## What this control does not address

Donors 001V, 027U and 029T each contribute six libraries (AT2 + FB + MV); each LAE donor
contributes two, and the LAE donor set is **entirely disjoint** from the other three arms'.
`duplicateCorrelation` fits one consensus correlation across blocks of six and two, so
AT2/FB/MV borrow strength across shared donors while LAE cannot. Omitting an LAE donor changes
eight libraries to six and nothing about that structure. Donor **count** is controlled; donor
**confounding** is not, and arguably the latter is the larger asymmetry.

Two further caveats belong with any write-up of these results:

- The rise in the all-four-cell-types share is a **power artefact**, not evidence against cell
  type-specificity. Removing libraries lowers power, fewer features survive, survivors are the
  strongest, and strong effects are more often shared — so that share must rise mechanically.
  By the same token, part of the fall in LAE-specific features is LAE losing a quarter of its
  libraries rather than a confound being removed.
- Specificity **rises** in some non-LAE cell types: at gene level AT2 and FB each rise in all
  four refits (+8 and +4 genes), at isoform level MV rises in two of four. This is
  reclassification — features previously co-called in LAE and X become X-only when LAE loses
  power — and it confirms the reviewer's mechanism is real. It does not support the
  reviewer's conclusion: the movements are small against LAE's −332 genes and −1,330 isoforms,
  the non-LAE specific total still falls, and LAE specificity remains roughly eleven times the
  next highest at gene level.

## Consumers

`figures/supplemental/SF06_EffectSizeSharing/` reads the saved fits.
