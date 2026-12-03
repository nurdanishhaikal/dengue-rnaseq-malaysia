# Host blood transcriptome in Malaysian dengue patients: a reproducible re-analysis

> Work in progress. Sections marked *TODO* are filled in as the analysis is done.

## Biological question

Which host genes and pathways change in the blood of dengue patients compared with healthy people, and do the main findings hold up when the public data is re-analysed with an open, reproducible workflow?

## Data

| | |
| --- | --- |
| Source | NCBI GEO [GSE279208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279208) |
| Raw reads | BioProject [PRJNA1171376](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1171376) |
| Original study | PubMed [39397194](https://pubmed.ncbi.nlm.nih.gov/39397194/), Institute for Medical Research, NIH Malaysia |
| Samples | 26 blood/PBMC samples: 10 healthy controls, 13 dengue with warning signs, 3 severe dengue |
| Platform | DNBSEQ-G400, GRCh38 |
| Downloaded | 4 December 2026 (`data/raw/DOWNLOADED.txt`) |

No data files are stored in this repository. `scripts/01_download_geo.py` downloads them from GEO.

## Methods

*TODO.* Planned:

1. Download per-sample count tables and sample metadata from GEO.
2. Build a gene-by-sample count matrix.
3. Differential expression (dengue vs healthy) with DESeq2 in R.
4. Volcano plot, heatmap and pathway enrichment.
5. Re-process a subset of raw reads with nf-core/rnaseq to check the counts.

Tool versions are recorded in `environment.yml` and in the report.

## How to run

```bash
python scripts/01_download_geo.py
# later steps added as the analysis is built
```

## Key result

*TODO: one figure and three sentences.*

## Limitations and what failed

- Only 3 severe dengue samples, so severe vs other comparisons have very little statistical power. The main comparison is dengue vs healthy.
- The public counts come from RSEM (expected counts, not whole numbers) produced by the original authors' pipeline, so they are rounded before DESeq2.
- The GEO files list the same 16,642 genes for every sample (mostly mRNA), far fewer than the ~60,000 annotated human genes. The original pipeline appears to have filtered genes before upload, and the filter is not documented. The nf-core re-processing step is meant to check this.
- The "xls" files on GEO are tab-separated text, not Excel, despite the file name.
- *TODO: add anything that fails or surprises during the analysis.*

## Folder structure

```
config/          settings used by the scripts
data/raw/        downloaded files (not in git)
data/processed/  count matrix and sample table (not in git)
scripts/         analysis scripts, run in number order
results/         small figures and tables only
report/          final report
```

## Author

Nur Danish Haikal, final-year Biotechnology student, Universiti Sains Malaysia.
