#!/usr/bin/env bash
# Step 5: re-process raw reads for 4 samples with nf-core pipelines.
# Run inside a GitHub Codespace (4-core, 16 GB RAM) from the repo root:
#   bash nextflow/run_nfcore.sh
#
# Why only 4 samples: all 26 runs are ~75 GB of FASTQ, more than a free
# Codespace can hold. 4 samples (2 healthy, 2 dengue with warning signs,
# ~12 GB) are enough to check whether our own counts agree with the counts
# the authors put on GEO (see nextflow/compare_counts.R).
#
# Why salmon: pseudo-alignment needs far less memory than STAR genome
# alignment (STAR needs ~32 GB RAM for the human genome).
set -euo pipefail

FETCHNGS_VERSION=1.12.0
RNASEQ_VERSION=3.14.0
GENCODE=46
OUT=nextflow/out

# 1. Download FASTQ files for the 4 runs listed in ids_subset.csv
nextflow run nf-core/fetchngs -r "$FETCHNGS_VERSION" -profile docker \
  --input nextflow/ids_subset.csv \
  --nf_core_pipeline rnaseq \
  --outdir "$OUT/fetchngs"

# 2. Quantify with nf-core/rnaseq (salmon only, no genome alignment)
BASE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE}
nextflow run nf-core/rnaseq -r "$RNASEQ_VERSION" -profile docker \
  --input "$OUT/fetchngs/samplesheet/samplesheet.csv" \
  --outdir "$OUT/rnaseq" \
  --fasta "$BASE/GRCh38.primary_assembly.genome.fa.gz" \
  --gtf "$BASE/gencode.v${GENCODE}.primary_assembly.annotation.gtf.gz" \
  --gencode \
  --skip_alignment --pseudo_aligner salmon \
  --max_cpus 4 --max_memory 15.GB

echo "Done. Gene counts: $OUT/rnaseq/salmon/salmon.merged.gene_counts.tsv"
echo "Next: Rscript nextflow/compare_counts.R"
