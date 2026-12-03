"""Step 1: download the GSE279208 count files and sample information from GEO.

What it does
------------
1. Downloads GSE279208_RAW.tar (one count file per sample) and unpacks it
   into data/raw/.
2. Downloads the series "family SOFT" file, which describes every sample,
   and turns it into data/processed/samples.csv (one row per sample, with
   its group).
3. Writes the download date to data/raw/DOWNLOADED.txt so the README can
   say exactly when the data was taken.

Why this way
------------
- We use GEO's file server (ftp.ncbi.nlm.nih.gov over HTTPS), which is meant
  for programs. The normal GEO web page blocks scripts.
- Only the Python standard library is used, so it runs without installing
  anything.
- If a file is already downloaded, it is not downloaded again.

Run from the project folder:
    python scripts/01_download_geo.py
"""

import csv
import datetime
import gzip
import tarfile
import urllib.request
from pathlib import Path

ACCESSION = "GSE279208"
BASE_URL = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{ACCESSION[:-3]}nnn/{ACCESSION}"

PROJECT = Path(__file__).resolve().parent.parent
RAW = PROJECT / "data" / "raw"
PROCESSED = PROJECT / "data" / "processed"


def download(url: str, dest: Path) -> Path:
    """Download url to dest, unless dest already exists."""
    if dest.exists():
        print(f"  already have {dest.name}")
        return dest
    print(f"  downloading {url}")
    urllib.request.urlretrieve(url, dest)
    return dest


def parse_soft(soft_gz: Path) -> list[dict]:
    """Read the family SOFT file and return one dict per sample.

    In the SOFT format each sample starts with a line '^SAMPLE = GSMxxxx'
    and its details follow as '!Sample_key = value' lines.
    """
    samples = []
    current = None
    with gzip.open(soft_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE"):
                current = {"gsm": line.split("=", 1)[1].strip()}
                samples.append(current)
            elif current is not None and line.startswith("!Sample_"):
                key, _, value = line.partition(" = ")
                key = key.removeprefix("!Sample_")
                if key == "title":
                    current["title"] = value
                elif key == "characteristics_ch1":
                    # e.g. "disease state: healthy" -> column "disease state"
                    name, _, val = value.partition(": ")
                    current[name] = val
                elif key == "supplementary_file_1":
                    current["file"] = value.rsplit("/", 1)[-1]
    return samples


def group_from_title(title: str) -> str:
    """Turn the sample title into a short group name.

    Titles look like 'Blood sample from healthy control 6' or
    'Blood sample from severe dengue patient 2'.
    """
    t = title.lower()
    if "healthy" in t:
        return "healthy"
    if "severe" in t:
        return "severe"
    if "warning" in t:
        return "warning_signs"
    return "unknown"


def main() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    PROCESSED.mkdir(parents=True, exist_ok=True)

    print("1. Count files")
    tar_path = download(f"{BASE_URL}/suppl/{ACCESSION}_RAW.tar", RAW / f"{ACCESSION}_RAW.tar")
    with tarfile.open(tar_path) as tar:
        tar.extractall(RAW / "counts", filter="data")
    n_files = len(list((RAW / "counts").glob("*")))
    print(f"  unpacked {n_files} files into data/raw/counts/")

    print("2. Sample information")
    soft = download(f"{BASE_URL}/soft/{ACCESSION}_family.soft.gz", RAW / f"{ACCESSION}_family.soft.gz")
    samples = parse_soft(soft)
    for s in samples:
        s["group"] = group_from_title(s.get("title", ""))
        s["condition"] = "healthy" if s["group"] == "healthy" else "dengue"

    columns = ["gsm", "title", "group", "condition", "disease state", "tissue", "file"]
    out = PROCESSED / "samples.csv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sorted(samples, key=lambda s: (s["group"], s["gsm"])))
    print(f"  wrote {len(samples)} samples to data/processed/samples.csv")

    counts = {}
    for s in samples:
        counts[s["group"]] = counts.get(s["group"], 0) + 1
    print(f"  groups: {counts}")

    (RAW / "DOWNLOADED.txt").write_text(
        f"{ACCESSION} downloaded on {datetime.date.today().isoformat()} from {BASE_URL}\n"
    )
    print("Done.")


if __name__ == "__main__":
    main()
