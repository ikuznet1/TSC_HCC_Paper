# Figure 2 — Mouse Liver TMT10 Phosphoproteomics (Panels A–D)

## Prerequisites
Download and decompress the GENCODE mouse vM36 protein-coding translations FASTA (used to extract 31-aa kinase-substrate flanking motifs around each localized phosphosite):
```bash
curl -LO https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.pc_translations.fa.gz
gunzip gencode.vM36.pc_translations.fa.gz
mv gencode.vM36.pc_translations.fa data/
```
(Or point to an existing copy via `GENCODE_FASTA=/path/to/gencode.vM36.pc_translations.fa ./run.sh`.)

## Run
```bash
./run.sh
```

## Contents
- `scripts/01_phosphoproteomics_phosr.R`: RUV batch correction & PCA (Panel A), limma differential phosphorylation excluding knocked-out TSC1 (Panel B), `PhosR` kinase-substrate heatmap & Signalomes (Panel C), and AKT vs. mTOR substrate logFC density plot (Panel D).
- `data/`: `Phosphoproteomics_peptides.csv` (Proteome Discoverer 3.1 report) and `Phospho_omics_mapping.csv`.
