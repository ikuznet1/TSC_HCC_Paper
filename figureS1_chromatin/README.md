# Figure S1 — Chromatin Redistribution, USF2/HDAC1 Occupancy, and ATAC/RNA Integration

Replication package for **Supplementary Figure 1 (Panels S1A–I)** of *"TFE3 released from inhibition by AKT/FLCN, rather than canonical mTORC1 activity, drives TSC-deficient HCC and exposes a target for CAR-T cells"*.

```bash
./run.sh            # regenerate all panels (S1A-I) and assemble figures/Figure_S1_assembled.pdf
./run.sh assemble   # re-assemble from existing panel PDFs only
```

Output: `figures/Figure_S1_assembled.pdf` — 170 × 250 mm vector PDF, **9 panels (A–I)**.

---

## Panel-to-Script Map

Raw sequencing data (CUT&RUN fragment BEDs, bedGraphs, Tn5-shifted ATAC-seq BAMs, yeast spike-in depth tables, and kallisto RNA-seq quantifications; deposited in NCBI GEO) are not bundled here. Each panel script runs fully offline from the compact cached intermediates in `data/`, while the upstream provenance scripts that generated those caches from raw alignments are also included in `scripts/`.

| Panel | Description | Plotting Script | Cached Input (`data/`) | Upstream Provenance Script(s) |
|---|---|---|---|---|
| **S1A** | Within-sample gained:unchanged signal ratio (H3K27ac `n = 3`/group; H3K4me3 `n = 3` except WT `n = 2`, 11 libraries total) | `52_coherence_panel.R` | `47_gained_unchanged_ratio.csv` | `33_integrated_conclusions.R` → `47_final_panels.R` |
| **S1B** | H3K27ac summit-anchored average profile (±2 kb, 500 thinned TSC-gained regions) | `47_final_panels.R` | `47_panel_matrices.rds` | `33_integrated_conclusions.R` → `47_final_panels.R` |
| **S1C** | H3K4me3 summit-anchored average profile (±2 kb, 212 TSC-gained regions; 11 libraries) | `47_final_panels.R` | `47_panel_matrices.rds` | `33_integrated_conclusions.R` → `47_final_panels.R` |
| **S1D** | Stacked H3K27ac (top, 500 regions) and H3K4me3 (bottom, 212 regions) heatmaps on shared `log1p(FPM)` scale | `47_final_panels.R` | `47_panel_matrices.rds` | `33_integrated_conclusions.R` → `47_final_panels.R` |
| **S1E** | Differential CUT&RUN region counts by contrast (equal-depth subsampled, `FDR < 0.1`, `logFC > 0`) | `47_final_panels.R` | `33_differential_summary.csv` | `33_integrated_conclusions.R` |
| **S1F** | 1-Mb-locus-collapsed RNA `log2FC (TSC LKO vs WT)` near gained vs. unchanged H3K27ac/H3K4me3 regions | `50_rna_and_atac_panels.R` | `50_rna_boxdata.csv`, `50_rna_concordance_locus.csv` | `33_integrated_conclusions.R` → `50_rna_and_atac_panels.R` |
| **S1G** | ATAC-seq (RPM) and yeast spike-in-scaled H3K27ac / H3K4me3 browser tracks at *Ctsb*, *Galc*, *Neu1*, *Uap1l1* | `49_tracks_grid.R` | `49_track_data.rds` | `49_tracks_grid.R` |
| **S1H** | HDAC1 and USF2 occupancy (% of own binding-site level) at own binding sites vs. H3K27ac-responsive regions | `76_panel_I.R` | `104_panelI_grouped.csv` | `89_panelI_size_selected.R` → `101_hdac1_vs_igg.R` & `98_panelI_final.R` → `104_correct_genotype_grouping.R` (`103_panelI_stats.R`, `105_propagate_ratio_ci.R`) |
| **S1I** | Out-of-sample RNA vs. ATAC `log2FC` concordance (`dKO vs TFE3 KO`, 42 genes within 25 kb of `FDR < 0.1` ATAC loci) | `72_panel_atac_v2.R` | `21_top_regions.csv`, `70_atac_rna_agreement.csv` | `19_atac_csaw_proper.R` → `21_tfe3ko_vs_dko_full.R` → `70_atac_rna_agreement.R` |

`47_final_panels.R` runs before `52_coherence_panel.R` (`run.sh` enforces this order). In `55_assemble_figure_S1.py`, the two stacked heatmap slots (`S1D_heatmap_h3k27ac.pdf` and `S1E_heatmap_h3k4me3.pdf`) share Panel **D**, matching the 9-panel **A–I** layout in the published figure.

---

## Experimental & Statistical Notes

- **Library counts (`n = 3` per genotype except WT H3K4me3 `n = 2`):** Cohorts comprise 12 mice (`WT`: 1706, 1749, 1750; `TSC LKO`: 1747, 1748, 1755; `TFE3 KO`: 1741, 1746, 1751; `dKO`: 1708, 1744, 1754). Mouse `1749_WT` lacks an H3K4me3 CUT&RUN library, so H3K4me3 analyses include **11 libraries** (WT `n = 2`, all other genotypes `n = 3`), whereas H3K27ac, USF2, HDAC1, IgG, ATAC-seq, and bulk RNA-seq each include all **12 libraries** (`n = 3`/genotype).
- **Equal-depth histone CUT&RUN differential analysis (`33_integrated_conclusions.R`):** H3K27ac and H3K4me3 are tested over external ENCODE mouse liver domains (`H3K27Ac_ENCFF279KZY.bed`, `H3K4me3_ENCFF692VTG.bed`) using equal-depth fragment subsampling per pairwise contrast followed by `edgeR` quasi-likelihood testing (`FDR < 0.1`), eliminating peak-calling circularity and sequencing-depth confounding.
- **Within-sample redistribution metric (Panel S1A):** The ratio of fragment density at TSC-gained regions (`FDR < 0.1`, `logFC > 0`) to unchanged regions (`FDR > 0.5`) cancels per-sample global scaling (depth, ploidy, spike-in efficiency). WT and TSC LKO (shaded) defined the gained set; TFE3 KO and dKO are out-of-sample tests showing 74% (H3K27ac) and 68% (H3K4me3) reversion in dKO.
- **Locus-collapsed RNA concordance (Panel S1F):** Genes within 25 kb of gained (`FDR < 0.1`, `logFC > 0`) vs. unchanged (`FDR > 0.5`) regions are collapsed to one median RNA `log2FC` per 1-Mb genomic locus before Wilcoxon rank-sum testing (`H3K27ac`: `p = 8.47e-26`; `H3K4me3`: `p = 1.75e-05`).
- **USF2 & HDAC1 co-repressor test (Panel S1H):** Uses sub-nucleosomal fragments (`<= 120 bp`) to evaluate whether a USF2–HDAC1 co-repressor occupies H3K27ac-responsive regions.
  - *HDAC1* (`89_panelI_size_selected.R` → `101_hdac1_vs_igg.R`): within-animal ratio of HDAC1 to IgG relative to promoter- and abundance-matched unchanged regions (null = `1.0`).
  - *USF2* (`98_panelI_final.R`): within-animal paired E-box (`CACGTG`) excess over CpG- and GC-matched palindromic control hexamers (`GACGTC`, `TCCGGA`; null = `0.0`), removing CpG-island composition confounding.
  - Both factors are rescaled to `% of own binding-site occupancy` (`104_correct_genotype_grouping.R`, `76_panel_I.R`). Per-genotype two-sided one-sample *t*-tests vs. `0` (`n = 3` mice/genotype; `* p < 0.05`, `** p < 0.01`, `n.s.` otherwise) confirm positive-control detection at own binding sites (including `TSC LKO USF2`, `p = 0.00768`, `**`; `dKO HDAC1`, `p = 0.00637`, `**`) and no significant occupancy at H3K27ac-responsive regions in any genotype (`p = 0.11–0.84`, all `n.s.`). Paired animal bootstrap (`105_propagate_ratio_ci.R`, `n = 9` no-TFE3-action animals: WT, TFE3 KO, dKO; 20,000 replicates) yields upper 95% occupancy bounds of **4%** (HDAC1) and **13%** (USF2) of own-site level.
- **ATAC-seq differential accessibility (Panel S1I):** `19_atac_csaw_proper.R` counts Tn5-shifted reads across genome-wide 150 bp sliding windows (50 bp spacing, mm10 blacklist excluded), applies `csaw::filterWindowsGlobal` (`>= 3x` over 10 kb background bins), and tests `dKO vs TFE3 KO` via `edgeR` quasi-likelihood + `csaw::combineTests`. `21_tfe3ko_vs_dko_full.R` outputs the 134 `FDR < 0.1` regions in `data/21_top_regions.csv`, and `70_atac_rna_agreement.R` matches the 42 expressed genes within 25 kb to bulk RNA-seq `log2FC (dKO vs TFE3 KO)` (`32/42 = 76.2%` sign concordance).

---

## Re-running Panel H Provenance Scripts Offline

Because `data/89_core_densities_sizesel.csv` and `data/98_densities.csv` are bundled, the entire Panel S1H statistical chain can be re-executed offline:

```bash
export FIGS1_ROOT="$(pwd)"
Rscript scripts/89_panelI_size_selected.R
Rscript scripts/101_hdac1_vs_igg.R
Rscript scripts/98_panelI_final.R
Rscript scripts/104_correct_genotype_grouping.R
Rscript scripts/103_panelI_stats.R
Rscript scripts/105_propagate_ratio_ci.R
```

---

## Layout & Typography

`scripts/_theme_S1.R` defines a single shared theme (`8.4 pt` base, `7 pt` labels, `6 pt` bold titles) and the `S1_BOX` panel geometry table read by both R plotting scripts and `scripts/55_assemble_figure_S1.py`. Panels are rendered at their exact physical dimensions and placed at scale `1.0` on a 170 × 250 mm page; the assembler fails immediately if any panel PDF disagrees with `S1_BOX`.

---

## Software Requirements

- **R** (`>= 4.3`) with `ggplot2`, `data.table`, `patchwork`, `ggrepel`, `GenomicRanges`, `Biostrings`, `edgeR`, `Rsamtools`, `TxDb.Mmusculus.UCSC.mm10.knownGene`, `org.Mm.eg.db`, `BSgenome.Mmusculus.UCSC.mm10` (plus `csaw`, `rtracklayer`, `SummarizedExperiment`, `dplyr` if re-running upstream raw-read scripts `19`, `21`, `33`).
- **Python 3** with `pypdf` and `reportlab`.

Genome build is **mm10 (GRCm38)** throughout (chromosomes stored in NCBI style `1..19` internally and prefixed with `chr` when querying `BSgenome`).

---

## Recomputing Intermediates from Raw Sequencing Data

To rebuild cached intermediates from GEO raw files instead of reusing `data/`, delete the target cache file and export the corresponding environment variables:

| Environment variable | Contents |
|---|---|
| `CUTRUN_FRAG` | Directory of per-library CUT&RUN fragment BEDs (`*.frag.bed.gz`) |
| `CUTRUN_BEDGRAPH` | Directory of per-library CUT&RUN bedGraphs (`*.bedgraph.gz`) for Panel S1G |
| `CUTRUN_PEAKS_DIR` | Directory of per-library blacklist-filtered MACS2 `*_peaks.narrowPeak` files (for `33_integrated_conclusions.R`) |
| `SPIKEIN_DIR` | Directory of yeast spike-in `*.seqDepth` files |
| `ATAC_BAM_DIR` | Directory of Tn5-shifted ATAC-seq BAMs (`1.shifted.bam`..`12.shifted.bam`) |
| `MM10_BLACKLIST` | Path to GRCm38/mm10 blacklist BED file |
| `ENCODE_LIVER_DIR` | Directory containing ENCODE mouse liver BEDs (`H3K27Ac_ENCFF279KZY.bed`, `H3K4me1_ENCFF470XUZ.bed`, `H3K4me3_ENCFF692VTG.bed`) |
| `RNA_DIR` | Directory containing per-mouse kallisto outputs (`<mouse>_output/abundance.tsv`) |
| `TX2GENE` | Transcript-to-gene symbol TSV mapping file |

```bash
CUTRUN_FRAG=/path/to/frag ./run.sh
```
