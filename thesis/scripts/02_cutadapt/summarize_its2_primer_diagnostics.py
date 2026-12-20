from pathlib import Path
from collections import defaultdict
from statistics import median
import json
import re

BASE = Path.home() / "a/analysis_output/ITS2/02_cutadapt/diagnostics"

for species in ("Cervus_elaphus", "Capreolus_capreolus"):
    folder = BASE / species
    groups = defaultdict(list)

    reports = sorted(folder.glob("*.json"))

    if len(reports) != 32:
        raise RuntimeError(
            f"Expected 32 reports for {species}, found {len(reports)}"
        )

    for report in reports:
        match = re.search(
            r"_([A-Za-z0-9]+)_L\d+\.json$",
            report.name
        )

        if not match:
            raise ValueError(f"Unexpected report name: {report.name}")

        run = match.group(1)

        data = json.loads(report.read_text())
        counts = data["read_counts"]

        total = counts["input"]
        if total == 0:
            raise ValueError(f"Empty input: {report.name}")

        r1 = counts["read1_with_adapter"] or 0
        r2 = counts["read2_with_adapter"] or 0

        groups[run].append({
            "total": total,
            "r1": r1,
            "r2": r2,
            "r1_pct": 100 * r1 / total,
            "r2_pct": 100 * r2 / total,
        })

    print(f"\n===== {species} =====")

    for run, rows in sorted(groups.items()):
        percentages = [row["r1_pct"] for row in rows]

        print(f"\nSequencing run: {run}")
        print(f"Samples: {len(rows)}")

        print(f"Lowest R1 matching: {min(percentages):.2f}%")
        print(f"Median R1 matching: {median(percentages):.2f}%")
        print(f"Highest R1 matching: {max(percentages):.2f}%")

        print(
            "Samples below 90% R1 matching:",
            sum(p < 90 for p in percentages)
        )

        print("\nFour lowest-matching samples (anonymized):")

        for row in sorted(rows, key=lambda x: x["r1_pct"])[:4]:
            print(
                f"Read pairs: {row['total']}; "
                f"R1: {row['r1_pct']:.2f}%; "
                f"R2: {row['r2_pct']:.2f}%"
            )
