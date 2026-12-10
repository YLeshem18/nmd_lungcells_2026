# audit_2026-12 — scripts for the December 2026 traceability review

Each script regenerates one number, or one family of numbers, cited in the response to
reviewers. Several of these quantities were originally computed in one-off commands and
never written to a file; these are those commands, saved.

The scripts compute and report. Where a choice of definition changes the answer, more than
one reading is printed so the choice is visible.

## Running them

Nothing is hardcoded. Paths resolve through two environment variables:

    NMD_PROJ          project root — the directory holding nmd_fig_data/ and supplemental_tables/
    NMD_REVISION_OUT  intermediates; defaults to <repo>/revision_2026/_out

R scripts locate `_lib/paths.R` by walking up from their own location, so the code tree and
the data tree may live in different directories. Python scripts read `NMD_PROJ` directly.

    NMD_PROJ=/path/to/project Rscript audit_2026-12/<script>.R
    NMD_PROJ=/path/to/project python -I -X utf8 audit_2026-12/<script>.py

**The data trees are not in this repository.** `nmd_fig_data/` and `supplemental_tables/`
have to be present at `NMD_PROJ` for any of this to run.

`a2_sweep.R` and `a2_threshold.R` read a fitted fgsea object from `NMD_REVISION_OUT`; run
`a2_leading_edge.R` first to write it. That takes roughly ten minutes — four fgsea fits over
about 15,000 gene sets.

## Contents

| script | what it computes |
|---|---|
| `a1_aggregation_grid.py` | For cell type-specific NMD isoforms, the share of parent genes expressed in the cell types where the isoform was not expressed, and the median parent-gene CPM there. Ten aggregations — per home set, per measured-in cell type, per treatment, pooled — with and without the home cell type, because the grain changes the range. Reads `r12b_spec.csv`. |
| `a2_leading_edge.R` | Reruns the short-read gene-level GSEA with the same parameters as `make_gsea_tables.R` (Hallmark + GO:BP + KEGG + Reactome, sets of 15–500, seed 42, ranked on mashr gene logFC) and keeps fgsea's `leadingEdge` column, which `make_gsea_tables.R` drops before writing. Saves the fitted object for the two below. |
| `a2_threshold.R` | Adjusted p values for the three UPR-related pathways across the four cell types, and how many cell types each is significant in at a given threshold. |
| `a2_sweep.R` | Leading-edge unions: for the three named pathways at several thresholds and under both cell-type rules, plus an exhaustive sweep over subsets of all UPR-related pathways. |
| `a3_restricted_filter.R` | Cell type-restricted isoform counts under two definitions — restricted across the DMSO samples only, and across all 26 samples — and the share of each that passes the DMSO expression filter. The filter is applied by subsetting the DGEList with `keep.lib.sizes = TRUE`. |
| `c12_longread_gene_level.R` | Long-read gene-level counts: genes tested and genes called NMD susceptible per cell type, the union across cell types, and the Spearman correlation of short-read against long-read gene log fold changes. |
| `make_gsea_tables.R` | Builds the gene-level and isoform-level GSEA supplemental tables. Included because it is the producer of those tables and was not previously in the repository. |

## Related scripts added in the same change, outside this directory

| path | what it computes |
|---|---|
| `R1-2b/r12b_v2.py` | writes `r12b_spec.csv`, the per-isoform table the A1 scripts read |
| `R1-2b/r12b_maintext_numbers.py` | the share of cell type-specific isoforms undetected elsewhere under DMSO that become detected elsewhere under SMG1i |
| `R1-2c-iii/r12c_iii_a4_odds_and_share.R` | odds of a gene being called NMD susceptible at the gene level given a called isoform, under two gene universes; and the median share of a gene's rise carried by its called isoforms |
| `R3-1_palou/palou_2x2_mechanism.py` | the Palou-Márquez target-versus-control 2×2, its McNemar exact p, and the breakdown by NMD trigger. Runs without the Palou supplementary workbook, which is another paper's data and is not redistributed — the pairs and annotations come from our own deposited `ST_palou_consensus_overlap.csv`. |
| `donor_control/donor_control_isoform_limma.R` | the limma arm of the donor-number control, alongside the existing mashr arm |
| `R1-5_protein/check_atf4_srsf2.py` | ORF identity for the called ATF4 and SRSF2 isoforms |
| `R1-5_protein/verify_r15b.py`, `r15b_v2.py` | the share of each gene's SMG1i-induced increase carried by its called isoforms |
| `R1-5_protein/atf4_junction_geometry.py` | exon-junction geometry relative to the stop codon; imports `nmd_checks/nmd_ejc_geometry.py` |
| `nmd_checks/nmd_ejc_geometry.py` | the geometry library, with its test suite `test_ejc_geometry.py` |

## Conventions worth stating once

- `adj.P.Val` in the 2026.3.10 mashr CSVs **is** the mashr lfsr; a call is `adj.P.Val < 0.05`
  and `logFC > 0`.
- The long-read tables code AT2 as `at`; the short-read tables code it as `at2`. Mixing the
  two silently reads the wrong file.
- Composite `::` gene identifiers, which SQANTI assigns to readthrough and fusion isoforms,
  can be counted whole, split into partners, or excluded, and the totals differ between the
  three. Each script states which it uses.
- `filterByExpr` must be applied to a subset of a DGEList with `keep.lib.sizes = TRUE`.
  Rebuilding a DGEList from a counts matrix discards `lib.size` and `norm.factors` and
  retains a different number of features.
- The 26 paper samples are AT2, FB and MV on three donors each and LAE on four; `DD_ALI` and
  the `DO` arm are excluded.
