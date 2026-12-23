#!/usr/bin/env python3

import argparse
import csv
from collections import defaultdict
from pathlib import Path


parser = argparse.ArgumentParser(
    description="Summarize top BLAST hits from a tabular CSV."
)

parser.add_argument(
    "--blast-csv",
    type=Path,
    required=True,
    help="Original 12-column BLAST CSV without a header."
)

parser.add_argument(
    "--query-fasta",
    type=Path,
    required=True,
    help="FASTA containing the BLAST query sequences."
)

parser.add_argument(
    "--output-csv",
    type=Path,
    required=True,
    help="Path for the summary CSV."
)

args = parser.parse_args()

BLAST = args.blast_csv.expanduser()
FASTA = args.query_fasta.expanduser()
OUTPUT = args.output_csv.expanduser()

if not BLAST.is_file() or not FASTA.is_file():
    parser.error("Input BLAST CSV or FASTA does not exist")

if OUTPUT.exists():
    parser.error("Output already exists; refusing to overwrite")

# Read query sequences to determine their actual lengths.
sequences = {}
current = None

with FASTA.open() as handle:
    for line in handle:
        line = line.strip()

        if line.startswith(">"):
            current = line[1:].split()[0]
            if current in sequences:
                raise ValueError(f"Duplicate FASTA ID: {current}")
            sequences[current] = ""

        elif line:
            if current is None:
                raise ValueError("Invalid FASTA format")
            sequences[current] += line

expected_ids = {f"query{i:02d}" for i in range(1, 10)}

if set(sequences) != expected_ids:
    raise ValueError("FASTA must contain query01–query09")

hits = defaultdict(list)

with BLAST.open(newline="") as handle:
    reader = csv.reader(handle)

    for row in reader:
        if not row:
            continue

        if len(row) != 12:
            raise ValueError(f"Expected 12 BLAST columns, found {len(row)}")

        query = row[0]

        if query not in sequences:
            raise ValueError(f"Unknown query ID: {query}")

        query_start = int(row[6])
        query_end = int(row[7])

        query_length = len(sequences[query])
        aligned_query_span = abs(query_end - query_start) + 1

        coverage = 100 * aligned_query_span / query_length

        hits[query].append({
            "query": query,
            "accession": row[1],
            "identity_pct": float(row[2]),
            "alignment_length": int(row[3]),
            "query_coverage_pct": coverage,
            "evalue": float(row[10]),
            "bit_score": float(row[11]),
        })

if set(hits) != expected_ids:
    raise ValueError(
        f"Expected hits for 9 queries, found {sorted(hits)}"
    )

summary = []

for query in sorted(hits):

    best = sorted(
        hits[query],
        key=lambda h: (
            -h["bit_score"],
            h["evalue"],
            -h["identity_pct"]
        )
    )[0]

    summary.append({
        "query": query,
        "accession": best["accession"],
        "identity_pct": f'{best["identity_pct"]:.2f}',
        "query_coverage_pct": f'{best["query_coverage_pct"]:.2f}',
        "alignment_length": best["alignment_length"],
        "evalue": f'{best["evalue"]:.2e}',
        "bit_score": best["bit_score"],
    })

columns = [
    "query",
    "accession",
    "identity_pct",
    "query_coverage_pct",
    "alignment_length",
    "evalue",
    "bit_score",
]

with OUTPUT.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=columns)
    writer.writeheader()
    writer.writerows(summary)

print(f"\nSaved: {OUTPUT}")
print(f"Queries: {len(summary)}")

print("\nBEST BLAST HITS")
print("-" * 80)

for row in summary:
    print(
        f'{row["query"]:8s} '
        f'{row["accession"]:15s} '
        f'Identity: {row["identity_pct"]:>6s}% '
        f'Coverage: {row["query_coverage_pct"]:>6s}% '
        f'E-value: {row["evalue"]}'
    )
