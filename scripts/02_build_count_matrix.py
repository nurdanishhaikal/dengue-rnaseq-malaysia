"""Step 2: combine the 26 per-sample count files into one gene x sample matrix.

Inputs  (from step 1)
    data/raw/counts/GSM*_*.xls.gz    one tab-separated table per sample
    data/processed/samples.csv       sample information

Outputs
    data/processed/counts.tsv        rows = Entrez gene IDs, columns = GSM IDs,
                                     values = read counts as published (RSEM
                                     expected counts, not yet rounded)
    data/processed/genes.tsv         Entrez ID, gene symbol, gene type

Why
---
- DESeq2 needs raw read counts in one matrix. TPM and FPKM are already
  normalised for gene length and library size, and DESeq2 models the
  count noise itself, so it must start from counts.
- Columns are named by GSM ID (GEO's sample ID), not the lab's own sample
  names, so every column can be traced back to GEO.
- The script checks that every file has the same genes in the same order
  and stops if not, instead of silently filling gaps.
- Rounding is left to the R step, so this file stays identical to what the
  authors published.

Run from the project folder:
    python scripts/02_build_count_matrix.py
"""

import csv
import gzip
from pathlib import Path

PROJECT = Path(__file__).resolve().parent.parent
COUNTS_DIR = PROJECT / "data" / "raw" / "counts"
PROCESSED = PROJECT / "data" / "processed"


def read_sample(path: Path) -> tuple[list[str], dict[str, str], dict[str, str], list[str]]:
    """Return gene IDs (in file order), symbols, types and read counts for one file."""
    ids, symbols, types, counts = [], {}, {}, []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        # Columns look like: Gene ID, Gene Symbol, Type, <name> FPKM, <name> Read Count, ...
        count_col = next(i for i, h in enumerate(header) if h.endswith("Read Count"))
        for row in reader:
            gene_id = row[0]
            ids.append(gene_id)
            symbols[gene_id] = row[1].strip("'")  # symbols are stored as 'A1BG'
            types[gene_id] = row[2]
            counts.append(row[count_col])
    return ids, symbols, types, counts


def main() -> None:
    with open(PROCESSED / "samples.csv", encoding="utf-8") as fh:
        samples = list(csv.DictReader(fh))

    gene_order = None
    matrix = {}  # gsm -> list of counts
    symbols, types = {}, {}

    for s in samples:
        ids, sym, typ, counts = read_sample(COUNTS_DIR / s["file"])
        if gene_order is None:
            gene_order = ids
            symbols, types = sym, typ
        elif ids != gene_order:
            raise SystemExit(f"Gene list in {s['file']} differs from the first file; stopping.")
        matrix[s["gsm"]] = counts

    gsms = [s["gsm"] for s in samples]
    with open(PROCESSED / "counts.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["entrez_id", *gsms])
        for i, gene_id in enumerate(gene_order):
            w.writerow([gene_id, *(matrix[g][i] for g in gsms)])

    with open(PROCESSED / "genes.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["entrez_id", "symbol", "type"])
        for gene_id in gene_order:
            w.writerow([gene_id, symbols[gene_id], types[gene_id]])

    print(f"Wrote {len(gene_order)} genes x {len(gsms)} samples to data/processed/counts.tsv")


if __name__ == "__main__":
    main()
