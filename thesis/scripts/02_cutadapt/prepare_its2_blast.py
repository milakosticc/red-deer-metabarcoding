#!/usr/bin/env python3

from collections import Counter
from pathlib import Path
import gzip
import csv
import argparse

HOME = Path.home()


parser = argparse.ArgumentParser(
    description="Select representative sequences for BLAST."
)

parser.add_argument(
    "--species",
    required=True,
    choices=["Cervus_elaphus", "Capreolus_capreolus"]
)

parser.add_argument("--sample", required=True)
parser.add_argument("--flowcell", required=True)

parser.add_argument(
    "--prefix",
    action="append",
    required=True,
    help="Diagnostic sequence prefix. Specify three times."
)

parser.add_argument(
    "--output-dir",
    type=Path,
    default=HOME / "a/analysis_output/ITS2/03_contamination_qc"
)

args = parser.parse_args()

PREFIXES = [p.upper() for p in args.prefix]

if len(PREFIXES) != 3:
    parser.error("Exactly three --prefix arguments are required")

if any(not p or any(b not in "ACGT" for b in p) for p in PREFIXES):
    parser.error("Prefixes must contain only A, C, G and T")

if len(set(PREFIXES)) != 3:
    parser.error("Prefixes must be distinct")

SOURCE = (
    HOME / "a/analysis_output/ITS2/02_cutadapt/unmatched"
    / args.species / args.flowcell / args.sample
)

OUT = args.output_dir.expanduser()
OUT.mkdir(parents=True, exist_ok=True)

FASTA = OUT / f"{args.sample}_16S_like_BLAST_candidates.fasta"
SUMMARY = OUT / f"{args.sample}_BLAST_candidates_summary.csv"

groups = {prefix: Counter() for prefix in PREFIXES}

files = sorted(SOURCE.glob("*_R1.unmatched.fastq.gz"))

if len(files) != 1:
    raise RuntimeError(
        f"Expected one unmatched R1 FASTQ in {SOURCE}, "
        f"found {len(files)}"
    )

with gzip.open(files[0], "rt") as handle:
    while True:
        header = handle.readline()
        if not header:
            break

        sequence_line = handle.readline()
        plus = handle.readline()
        quality_line = handle.readline()

        if not sequence_line or not plus or not quality_line:
            raise RuntimeError("Incomplete FASTQ record")

        seq = sequence_line.strip().upper()
        quality = quality_line.strip()

        if not header.startswith("@") or not plus.startswith("+"):
            raise RuntimeError("Invalid FASTQ record")

        if len(seq) != len(quality):
            raise RuntimeError("Sequence/quality length mismatch")

        if len(seq) < 100:
            continue

        for prefix in PREFIXES:
            if seq.startswith(prefix):
                groups[prefix][seq] += 1
                break

records = []

for group_number, prefix in enumerate(PREFIXES, start=1):
    for sequence, count in groups[prefix].most_common(3):
        records.append({
            "id": f"query{len(records)+1:02d}",
            "group": group_number,
            "prefix": prefix,
            "count": count,
            "length": len(sequence),
            "sequence": sequence,
        })

if len(records) != 9:
    raise RuntimeError(f"Expected 9 sequences, found {len(records)}")

if FASTA.exists() or SUMMARY.exists():
    raise RuntimeError("Output already exists; refusing to overwrite")

with FASTA.open("w") as handle:
    for record in records:
        handle.write(f">{record['id']}\n")
        sequence = record["sequence"]
        for i in range(0, len(sequence), 80):
            handle.write(sequence[i:i+80] + "\n")

with SUMMARY.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=["id", "group", "prefix", "count", "length"]
    )
    writer.writeheader()
    for record in records:
        writer.writerow({
            key: record[key]
            for key in writer.fieldnames
        })

print("FASTA:", FASTA)
print("Summary:", SUMMARY)
print("\nSelected sequences:")

for record in records:
    print(
        record["id"],
        "group:", record["group"],
        "observed:", record["count"],
        "length:", record["length"]
    )
