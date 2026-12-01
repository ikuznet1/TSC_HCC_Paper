# Figure S1 — replication package

Regenerates Figure S1 of *"TFE3 released from inhibition by AKT/FLCN, rather than canonical mTORC1 activity, drives TSC-deficient HCC and exposes a target for CAR-T cells"* from bundled intermediates.

```bash
./run.sh            # regenerate all ten panels and assemble
./run.sh assemble   # re-assemble from existing panel PDFs only
```

Output: `figures/Figure_S1_assembled.pdf` — 170 × 250 mm, panels A–J, vector throughout.

---

## What is and is not in this package

The raw sequencing data are **not** included. The CUT&RUN fragment BEDs (97 libraries), ATAC BAMs and
RNA quantifications total several hundred gigabytes. Each panel script therefore reads a cached
intermediate from `data/`. The code that computes those intermediates from raw data is still present
in each script and runs automatically if you delete the cache — but it needs the original volumes
mounted, and the scripts will say so rather than failing obscurely.

| panel | script | reads | recompute needs |
|---|---|---|---|
| A | `52_coherence_panel.R` | `47_gained_unchanged_ratio.csv` | CUT&RUN fragment BEDs |
| B, C, D, E, F | `47_final_panels.R` | `47_panel_matrices.rds`, `33_res.rds` | CUT&RUN fragment BEDs |
| G | `50_rna_and_atac_panels.R` | `50_rna_boxdata.csv` | RNA quantifications (~12 GB) |
| H | `49_tracks_grid.R` | `49_track_data.rds` | bedGraphs, ATAC BAMs, spike counts |
| I | `76_panel_I.R` | `75_core_densities.csv`, `80_ebox_profile_corrected.csv`, `81_i2_bars.csv`, `data/tf_peaks/` | fragment BEDs |
| J | `72_panel_atac_v2.R` | `21_top_regions.csv`, `70_atac_rna_agreement.csv` | ATAC csaw objects, RNA |

`47_final_panels.R` must run before `52_coherence_panel.R`: the first writes the gained:unchanged
ratio table that the second draws panel A from. `run.sh` enforces the order.

---

## Layout and typography are enforced, not eyeballed

Two constraints govern the figure: it fits one 170 × 250 mm artboard, and every panel carries the
same type size. Together these forbid the usual approach of drawing panels at convenient sizes and
scaling them to fit — a panel placed at 0.7× has 70% the type size of its neighbour.

So **nothing is scaled at assembly**. `scripts/_theme_S1.R` holds one theme (8.4 pt base, 7 pt
labels, 6 pt bold titles) *and* the table of panel boxes. Each R script renders its panel at exactly
the box it will occupy; the Python assembler only translates panels into position. Both sides read
the same `S1_BOX` table, and the assembler **hard-fails** if a panel's PDF does not match its
declared box, rather than silently rescaling it. If a panel does not fit, change the box in
`_theme_S1.R` and re-run that panel — do not scale it at assembly.

The assembler also checks that the content fits the artboard in both dimensions, and warns when a
panel letter would land inside a neighbouring panel.

---

## Statistical choices worth knowing before reading the figure

These are the decisions that most affect how the panels should be interpreted. Each was arrived at
by testing an alternative that failed.

**Backgrounds are matched, not genomic.** Regions that gain H3K27ac are promoter-shifted (54% vs
23%) and higher-abundance (median logCPM 5.09 vs 2.94) than unchanged regions. Any comparison
against a genomic or unmatched background recovers those two facts instead of the biology. Several
claims did not survive matching on promoter status and abundance and were removed from the figure:
a CLEAR-box motif enrichment (the box occurs at 14 of 5,062 gained regions, and an unbiased 8-mer
scan ranks the best E-box word 186th of 32,681), a gene-ontology signature (which matched
CpG-island promoter content rather than a lysosomal programme), and published liver TFE3 occupancy
(OR 1.15, p = 0.17 once matched).

**Peak overlap is not used as a quantitative measure.** Peak calling is depth-thresholded, so region
sets that differ in read depth differ in peak detection at equal true occupancy. Signal measured at
sequence anchors is used instead. The same quantity read three ways illustrates why: USF2 at gained
regions is OR 11.4 by unmatched peak overlap, 3.57 matched, and 1.09 by focal signal.

**The USF2 and HDAC1 peak sets are validated outside themselves.** A factor's enrichment at its own
peaks restates the criterion by which those peaks were called, so it is used in panel I only as the
assay's detection scale, never as a control. USF2 is supported by a composition-corrected E-box at
its summits (`80_ebox_profile_corrected.R` — raw motif density is confounded by the GC content of
peaks and made motif-less HDAC1 peaks look E-box-centred) and by 47.9% of its top-quintile peaks
recurring in ENCODE mouse USF2 ChIP-seq against 2.1% of accessible liver chromatin
(`79_species_matched_validation.R`). Those ENCODE peaks are mm10, the same build as the CUT&RUN, so
no liftOver or ortholog mapping is involved — an earlier whole-genome ortholog design could not tell
the two mouse peak sets apart (OR 3.45 vs 3.59) and was replaced. HDAC1 has no motif and no mouse
ENCODE dataset; it is supported instead by a size-matched discriminative test against human HepG2,
where our HDAC1 peaks fall toward HDAC1/SIN3A-only sites and our USF2 peaks the opposite way.

**Panel I's enrichment values are small because the metric is conservative.** Fragment density is
averaged over 300 bp rather than taken as summit pileup, the denominator is promoter- and
abundance-matched *open* chromatin rather than genomic background, and the whole ratio is divided by
IgG in the same animal. A bound site therefore returns 1.53 (USF2) and 1.19 (HDAC1). Those own-site
values are **not** the yardstick for the gained bars, because they assume 100% occupancy at full
strength and are measured over 300 bp where the gained regions average 837 bp. The yardstick is what
full occupancy would return — one own-strength site per gaining region, averaged over its width —
which is 1.19 for USF2 and 1.07 for HDAC1 (`83_i2_occupancy_bound.R`). Against that, HDAC1 reaches
-51% (95% CI -92% to -10%) and USF2 reaches 46% (95% CI -2% to 95%). **Only HDAC1 is a negative.**
USF2 excludes full occupancy marginally and excludes nothing below it, so it is reported as
unresolved, not as absence. Window width is not the cause — measured in 300 bp windows USF2 moves
only from 1.088 to 1.105 (`82_window_width_calibration.R`). The bar values
are computed by `81_i2_bars.R` and read from `81_i2_bars.csv`; they are not written into the figure
script, because a hardcoded number survives every re-run that should have changed it. That script
also confirms the control regions carry HDAC1 peaks at only 0.28%, so HDAC1's narrow range is its
channel rather than a spoiled denominator.

**Peak sets are treated as mixtures.** USF2's strongest quintile carries E-boxes at 2.84× and its
weakest at 1.54×, so whole-set statistics are diluted toward 1. Panel I's analyses use the top
quintile of each factor. HDAC2 is excluded entirely: 115 peaks against a 155-peak false-positive
floor obtained by calling IgG against IgG under identical settings.

**With n = 3 the exact permutation is the test.** All ten distinct 3v3 labellings are enumerated and
the true one ranked. Its floor is p = 0.100, so no comparison at this n can be significant at 0.05
however large the effect. Leave-one-out is *not* used: removing one of three animals destabilises
the estimate whether or not an effect is real, so its instability carries no information.

**Negatives are bounded by power.** Panel I reports no genotype-dependent change in USF2 or HDAC1
occupancy (exact p = 0.30 and 0.20) with ~45% within-group coefficient of variation. That design
could only have detected near-complete displacement, which is what the legend says — absence of
evidence bounded by power, not evidence of absence.

**Panel I tests a specific published model.** USF2 with HDAC1 has been reported to occupy CLEAR
motifs and repress lysosomal genes in competition with TFEB (Kim et al., *Nat Commun* 2024;15:8334),
which predicts USF2/HDAC1 occupancy at the H3K27ac-gaining regions and its loss when Tsc1 is
deleted. Neither is observed. The panel is that test, not an open-ended negative.

**Panel A's shaded contrast is circular by construction.** The gained regions were defined by the
TSC LKO versus wild-type comparison, so TSC LKO exceeding wild type there is guaranteed by
selection. The evidence in that panel is the dKO reversion and the held-out replication: defining
regions in two animals per genotype and measuring them in the held-out animals returns 68% of the
in-sample effect across all three splits.

---

## Requirements

R with `ggplot2`, `data.table`, `patchwork`, `ggrepel`, `GenomicRanges`, `Biostrings`, `edgeR`,
`Rsamtools`, `TxDb.Mmusculus.UCSC.mm10.knownGene`, `org.Mm.eg.db`, `BSgenome.Mmusculus.UCSC.mm10`.
Python 3 with `pypdf` and `reportlab`. `run.sh` checks for all of these and names anything missing.

Genome build is mm10 throughout. Chromosome names are stored without the `chr` prefix in the
analysis objects and added back when querying BSgenome — a mismatch here silently returns zero
overlaps rather than erroring, so it is worth preserving if the scripts are modified.

## Provenance

Peak calls in `data/tf_peaks/` were generated with MACS2 (`--nomodel -q 0.01 --keep-dup all`,
BEDPE) from all twelve mice pooled per target and evenly strided to a common depth, against pooled
IgG. Striding rather than taking the first *n* fragments matters: the pooled files are concatenated
mouse-by-mouse, so `head` returns a genotype-biased subsample and would make peak positions
correlate with genotype. `TFE3m18_peaks.narrowPeak` was called at 18M vs 18M against the TFE3
channel in Tfe3-null animals; it is retained for reference but **is not used in the figure**, because
IgG separates those genotypes as well as TFE3 does (ratio 0.92), showing the peaks reflect the
chromatin difference rather than TFE3 occupancy.

## Pointing at raw data

If you delete a cache and want the script to recompute, set the relevant variable to your copy of
the raw data. Defaults are the paths used during the original analysis.

| variable | contents |
|---|---|
| `CUTRUN_FRAG` | CUT&RUN fragment BEDs, one gzipped file per library |
| `CUTRUN_BEDGRAPH` | per-library bedGraph coverage, for the track panel |
| `ATAC_BAM_DIR` | Tn5-shifted ATAC BAMs |
| `SPIKEIN_DIR` | yeast spike-in `.seqDepth` files |
| `RNA_DIR` | kallisto output, one `<mouse>_output/abundance.tsv` per animal |
| `TX2GENE` | transcript-to-gene mapping used for the RNA panel |

```bash
CUTRUN_FRAG=/path/to/frag ./run.sh
```
