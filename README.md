# Host blood transcriptome in Malaysian dengue patients: a reproducible re-analysis

Re-analysis of public RNA-seq data from 16 dengue patients and 10 healthy controls in Malaysia (GEO GSE279208), using DESeq2 and gene set enrichment in R. Full write-up: [report/report.md](report/report.md).

## Biological question

Which host genes and pathways change in the blood of dengue patients compared with healthy people, and do the findings hold up when the public data is re-analysed with an open, reproducible workflow?

## Key result

![Volcano plot](results/figures/volcano.png)

- 1,343 genes differ between dengue and healthy blood (970 up, 373 down; adjusted p < 0.05, at least 2-fold).
- The strongest signal is the interferon-stimulated gene *IFI27* (about 330-fold higher), together with other antiviral genes (*ISG15*, *RSAD2*, *IFI44L*).
- Most other top genes drive cell division and plasma-cell function (*CDK1*, *BUB1*, *SDC1*/CD138, *MZB1*, *JCHAIN*). This fits the large wave of antibody-producing plasmablasts seen in acute dengue, and pathway analysis agrees (E2F targets, G2M checkpoint, interferon response, unfolded protein response).

## Data

| | |
| --- | --- |
| Source | NCBI GEO [GSE279208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279208) |
| Raw reads | BioProject [PRJNA1171376](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1171376) (26 paired-end runs, list in `nextflow/sra_runs.csv`) |
| Original study | PubMed [39397194](https://pubmed.ncbi.nlm.nih.gov/39397194/), Institute for Medical Research, NIH Malaysia |
| Samples | 26 blood/PBMC samples: 10 healthy controls, 13 dengue with warning signs, 3 severe dengue |
| Platform | DNBSEQ-G400, GRCh38 |
| Downloaded | 4 December 2026 (`data/raw/DOWNLOADED.txt`) |

No data files are stored in this repository. The scripts download them from GEO.

## Methods

1. **Download** (`scripts/01_download_geo.py`): per-sample count tables and sample metadata from GEO's file server.
2. **Count matrix** (`scripts/02_build_count_matrix.py`): 16,642 genes × 26 samples.
3. **QC and differential expression** (`scripts/03_deseq2.R`): rounded RSEM counts, genes with ≥10 reads in ≥10 samples (13,263 kept), DESeq2 with `~ condition` (healthy as reference), VST for PCA and sample distances, apeglm-shrunk fold changes.
4. **Enrichment** (`scripts/04_enrichment.R`): fgsea on MSigDB Hallmark sets (genes ranked by Wald statistic), and GO Biological Process over-representation with clusterProfiler using all tested genes as background.
5. **Raw-read check** (`nextflow/`): nf-core/fetchngs + nf-core/rnaseq (salmon) for 4 samples, to compare against the published counts. Prepared, not yet run (see Limitations).

Versions: R 4.6.2, Bioconductor 3.24, DESeq2 1.54.0, apeglm 1.36.0, fgsea 1.40.0, clusterProfiler 4.22.1, msigdbr 26.1.1, Python 3.13. Full list: `results/sessionInfo.txt`.

## How to run

```bash
python scripts/01_download_geo.py && python scripts/02_build_count_matrix.py
Rscript scripts/00_install_r_packages.R
Rscript scripts/03_deseq2.R && Rscript scripts/04_enrichment.R
```

Runs in a few minutes on a laptop with 4 GB RAM. Outputs go to `results/`.

Optional raw-read check (needs a 4-core, 16 GB machine, e.g. GitHub Codespaces using `.devcontainer/`):

```bash
bash nextflow/run_nfcore.sh && Rscript nextflow/compare_counts.R
```

## Limitations and what failed

- **Published counts, not raw reads.** The counts come from the original authors' BGI pipeline (RSEM, Bowtie2). GEO lists the same 16,642 genes for every sample, far fewer than all human genes, so an undocumented gene filter was applied. The nf-core check is written but not run yet, because the laptop used had 3.4 GB RAM.
- **RSEM expected counts are not whole numbers**, so they are rounded before DESeq2.
- **Only 3 severe dengue samples.** The main comparison pools all dengue cases. Severe-only results are exploratory.
- **No clinical covariates on GEO** (day of illness, age, sex, serotype, infection history), so none could be adjusted for. Part of the signal reflects changes in blood cell composition, for example more plasmablasts, not only changes inside cells.
- **One warning-signs sample clusters with healthy controls** in the PCA. It was kept; the likely reason (later sampling or milder illness) cannot be checked without day-of-illness data.
- Down-regulated GO terms are mostly neural development terms, likely gene-family overlap rather than blood biology, so they are not interpreted.
- What failed along the way: GEO web pages block scripts (used GEO's file server and NCBI E-utilities instead); the "xls" files are plain tab-separated text; two R annotation packages install only from source; ENA's API was unreachable, so run info came from NCBI SRA.

## Folder structure

```
.devcontainer/   GitHub Codespaces setup for the nf-core step
config/          settings used by the scripts
data/raw/        downloaded files (not in git)
data/processed/  count matrix, sample table, full DESeq2 table (not in git)
nextflow/        nf-core raw-read check (SRA run list, run script, comparison)
report/          full write-up
results/         figures, tables of significant genes and pathways, sessionInfo
scripts/         analysis scripts, run in number order
```

## Author

Nur Danish Haikal, final-year Biotechnology student, Universiti Sains Malaysia.
