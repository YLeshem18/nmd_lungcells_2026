# Revision 2026 — analyses added in response to review

Code written for the Genome Research revision (reviews received 2026-11-05). One directory
per reviewer point. Figure scripts live in `../Figures/` alongside the original ones, because
they are the same kind of thing; the analyses that feed them live here.

## Running

Every script resolves its paths through `_lib/paths.R` or `_lib/paths.py`. Nothing is
hardcoded. Run from the project root, or set `NMD_PROJ`:

```bash
Rscript revision_2026/R3-5/ptl_per_donor.R
NMD_PROJ=/path/to/project python revision_2026/R1-3b/r13b_catalogue.py
```

| variable | meaning | default |
|---|---|---|
| `NMD_PROJ` | project root | `.` |
| `NMD_REVISION_OUT` | intermediates shared between numbered steps | `<proj>/revision_2026/_out` |
| `NMD_PALOU_XLSB` | Palou-Márquez Supplementary Data 2 (external download) | `<proj>/external/13059_2025_3727_MOESM2_ESM.xlsb` |

`_out/` is intermediates only and is not tracked.

## What is here

| directory | reviewer point | what it answers |
|---|---|---|
| `R1-2a/` | R1-2a | Read depth per sample by cell type. Totals are reads **assigned to isoforms** and land 21 reads from the published 341,638,920 — the script header explains why; keep it. |
| `R1-2b/` | R1-2b | Expression of cell type-specific vs shared NMD susceptible isoforms. |
| `R1-2c-i/` | R1-2c-i | Short-read vs long-read beta correlation (Spearman 0.73–0.75). |
| `R1-2c-ii/` | R1-2c-ii | Short-read splice-junction support. **14 scripts, run `00` → `13` in order** — each step reads the previous step's output from `NMD_REVISION_OUT`. |
| `R1-2c-iii/` | R1-2c-iii | Cell type-specific isoform statistics. |
| `R1-3b/` | R1-3b | Catalogue on combined DMSO + SMG1i; feeds `../Figures/make_SF_R1-3b.R` (SF44, SF45). |
| `R3-1_palou/` | R3-1 | Overlap with the Palou-Márquez (2025) consensus NMD target set, at transcript level. |
| `R3-5/` | R3-5 | Percent transcriptional output lost: the gene-level measure, the reproduction of the published values, and three diagnostics the Methods cite. |
| `donor_control/` | R3-9 | Leave-one-LAE-donor-out refits at both resolutions. |
| `_lib/` | — | `paths.R`, `paths.py`, and the `xlsx_read` / `docx_text` readers several scripts import. |

## Known defects — read before running

**`R1-2c-ii/r12cii_06_cmh_annot.R` has a block that silently returns zeros.** The 2-junction
inclusion/skipping section does a `dcast` on a non-unique key and yields zeros rather than
failing. Its CMH output is unaffected and correct. Fix or strip that block before relying on
it; it does not announce itself.

**`../Figures/make_panels.R` panel A needs `hexbin`.** Without it the code falls back to
`geom_bin2d` and Figure 1A renders squares instead of hexagons, with no warning.
`install.packages("hexbin")` before rendering.

## Reproduction guards

Several scripts assert published values before computing anything new, and stop if the
assertion fails — a baseline that does not reproduce should halt the run rather than produce
deltas against a wrong reference.

| script | asserts |
|---|---|
| `donor_control/donor_control_isoform.R` | 162,800 tested; union 34,387; core 19,803; specific 9,154; LAE-specific 7,637 |
| `donor_control/donor_control_gene.R` | 25,955 tested; union 3,736; 1,672 / 717 / 1,347; significant 3,122–6,753; 49–67% susceptible |
| `../Figures/make_PTL_R3-5.R` | published all-isoform PTL (14.4 AT2, 18.2 LAE) before restricting |
| `R3-5/c5b_ptl_gene_published.R` | published PTL-gene (11.1 AT2, 12.5 MV) and PTL-iso (14.4, 18.2) |
| `../Figures/make_panels.R` | core isoform count 19,803 and the other panel totals |

## Superseded, deliberately not included

- The hybrid PTL measure (NMD isoforms at raw CPM against an un-deflated productive
  compartment) — mixed scales, understates by up to 1.1 pp.
- The intermediate two-bar Figure 2A.
- The cross-platform PTL-gene (short-read gene calls applied to long-read isoform CPM):
  built on the premise that the published PTL-gene was short-read, which it is not.
- `make_panelE_v2.R`, folded into `make_panels.R`.
- The gene-level Palou overlap: Palou pairs a target with a control **of the same gene**, so a
  gene-level comparison makes the two groups identical and cannot measure specificity at all.
  The transcript-level version in `R3-1_palou/` replaces it.
