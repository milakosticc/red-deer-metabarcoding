#!/usr/bin/env python3

import argparse
import csv
import gzip
from pathlib import Path

HOME = Path.home()

DATA = HOME / "a/samples"
BASE = HOME / "a/analysis_output/ITS2/02_cutadapt"

SOURCE = BASE / "reports/ITS2_primer_matching_summary.csv"


# Diagnostic motif in raw R1 reads.
# This motif alone does not prove bacterial origin.
parser = argparse.ArgumentParser(
    description="Quantify a diagnostic motif in ITS2 sequencing reads."
)

parser.add_argument(
    "--motif",
    required=True,
    help="Diagnostic DNA motif supplied at runtime."
)

parser.add_argument(
    "--offset",
    type=int,
    default=4,
    help="Zero-based position where the motif begins."
)

parser.add_argument(
    "--output-csv",
    type=Path,
    required=True,
    help="Output CSV path. Existing files will not be overwritten."
)

args = parser.parse_args()

OUTPUT = args.output_csv.expanduser()

if OUTPUT.exists():
    parser.error(f"Output already exists: {OUTPUT}")

if not OUTPUT.parent.is_dir():
    parser.error(f"Output directory does not exist: {OUTPUT.parent}")


MOTIF = args.motif.upper()

if not MOTIF or any(base not in "ACGT" for base in MOTIF):
    parser.error("--motif must contain only A, C, G and T")

if args.offset < 0:
    parser.error("--offset cannot be negative")


with SOURCE.open(newline="") as f:
    reader = csv.DictReader(f)
    columns = list(reader.fieldnames)
    rows = list(reader)

if len(rows) != 64:
    raise RuntimeError(f"Expected 64 rows, found {len(rows)}")

columns.append("r1_16S_like_motif_pairs")

for row in rows:

    species = row["species"]
    sample = row["sample"]
    flowcell = row["flowcell"]

    folder = DATA / species / "Plants_ITS" / sample

    files = list(
        folder.glob(f"*_{flowcell}_L*_1.fq.gz")
    )

    if len(files) != 1:
        raise RuntimeError(
            f"Expected one original R1 FASTQ for "
            f"{species}/{sample}/{flowcell}, found {len(files)}"
        )

    total = 0
    hits = 0

    with gzip.open(files[0], "rt") as handle:

        while True:

            header = handle.readline()

            if not header:
                break

            seq_line = handle.readline()
            plus = handle.readline()
            qual = handle.readline()

            if not seq_line or not plus or not qual:
                raise RuntimeError(
                    f"Incomplete FASTQ record: {files[0]}"
                )

            seq = seq_line.rstrip("\r\n").upper()
            quality = qual.rstrip("\r\n")

            if (
                not header.startswith("@")
                or not plus.startswith("+")
                or len(seq) != len(quality)
            ):
                raise RuntimeError(
                    f"Invalid FASTQ record: {files[0]}"
                )

            total += 1

            if seq[args.offset:args.offset + len(MOTIF)] == MOTIF:
                hits += 1

    expected = int(row["total_pairs"])

    if total != expected:
        raise RuntimeError(
            f"Read count mismatch for {sample}/{flowcell}: "
            f"{total} != {expected}"
        )

    row["r1_16S_like_motif_pairs"] = hits

    row["16S_like_pct"] = (
        f"{100 * hits / total:.2f}"
        if total else "0.00"
    )

with OUTPUT.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns)
    writer.writeheader()
    writer.writerows(rows)

print(f"\nSaved: {OUTPUT}")
print(f"Rows: {len(rows)}")

print("\nTOP 10 BY 16S-LIKE MOTIF PERCENTAGE:")

for row in sorted(
    rows,
    key=lambda r: float(r["16S_like_pct"]),
    reverse=True
)[:10]:

    print(
        f'{row["species"]:22s} '
        f'{row["sample"]:9s} '
        f'{row["flowcell"]:12s} '
        f'{row["16S_like_pct"]:>6s}%'
    )

print(
    "\nTOTAL MOTIF-POSITIVE READ PAIRS:",
    sum(int(r["r1_16S_like_motif_pairs"]) for r in rows)
)
