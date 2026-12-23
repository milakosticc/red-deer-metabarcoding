#!/usr/bin/env python3

import csv
import json
from pathlib import Path
from collections import defaultdict

root = (
    Path.home()
    / "a/analysis_output/ITS2/02_cutadapt/reports"
)

output = root / "ITS2_primer_matching_summary.csv"

columns = [
    "species",
    "sample",
    "flowcell",
    "total_pairs",
    "primer_matched_pairs",
    "primer_unmatched_pairs",
    "unmatched_pct",
    "16S_like_pct",
]

rows = []

for file in sorted(root.glob("*/*/*/*.json")):

    species, flowcell, sample, _ = file.relative_to(root).parts

    with open(file) as f:
        data = json.load(f)

    counts = data["read_counts"]

    total = counts["input"]
    matched = counts["output"]
    unmatched = counts["filtered"]["discard_untrimmed"]

    if unmatched is None:
        raise ValueError(f"Missing unmatched count: {file}")

    if total != matched + unmatched:
        raise ValueError(f"Read-count mismatch: {file}")

    rows.append({
        "species": species,
        "sample": sample,
        "flowcell": flowcell,
        "total_pairs": total,
        "primer_matched_pairs": matched,
        "primer_unmatched_pairs": unmatched,
        "unmatched_pct": round(100 * unmatched / total, 2),
        "16S_like_pct": "",
    })

# Validate expected dataset structure
if len(rows) != 64:
    raise ValueError(f"Expected 64 rows, found {len(rows)}")

sample_runs = defaultdict(set)

for row in rows:
    key = (row["species"], row["sample"])
    sample_runs[key].add(row["flowcell"])

if len(sample_runs) != 32:
    raise ValueError("Expected 32 unique biological samples")

if any(len(runs) != 2 for runs in sample_runs.values()):
    raise ValueError("Each ITS2 sample must have two flowcells")

with open(output, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns)
    writer.writeheader()
    writer.writerows(rows)

print(f"Saved: {output}")
print(f"Rows: {len(rows)}")

total = sum(r["total_pairs"] for r in rows)
matched = sum(r["primer_matched_pairs"] for r in rows)
unmatched = sum(r["primer_unmatched_pairs"] for r in rows)

print("\nOVERALL SUMMARY")
print(f"Total pairs:     {total:,}")
print(f"Matched pairs:   {matched:,}")
print(f"Unmatched pairs: {unmatched:,}")
print(f"Unmatched:       {100 * unmatched / total:.2f}%")

print("\nTOP 10 HIGHEST UNMATCHED PERCENTAGES")

for row in sorted(
    rows,
    key=lambda r: r["unmatched_pct"],
    reverse=True
)[:10]:
    print(
        f'{row["species"]:22s} '
        f'{row["sample"]:9s} '
        f'{row["flowcell"]:12s} '
        f'{row["unmatched_pct"]:6.2f}%'
    )
