from pathlib import Path
from collections import Counter
import gzip
import json

HOME = Path.home()
REPORTS = HOME / "a/analysis_output/ITS2/02_cutadapt/diagnostics"
DATA = HOME / "a/samples"

for species in ("Cervus_elaphus", "Capreolus_capreolus"):

    reports = []

    for path in (REPORTS / species).glob("*.json"):
        if "_HKYN7DRX7_" not in path.name:
            continue

        counts = json.loads(path.read_text())["read_counts"]
        total = counts["input"]
        matched = counts["read1_with_adapter"] or 0

        if total:
            reports.append((matched / total, path))

    if not reports:
        raise RuntimeError(f"No reports for {species}")

    fraction, worst_report = min(reports)
    stem = worst_report.stem

    folder = DATA / species / "Plants_ITS"
    matches = list(folder.glob(f"*/{stem}_1.fq.gz"))

    if len(matches) != 1:
        raise RuntimeError(f"Expected one R1 file, found {len(matches)}")

    r1 = matches[0]
    r2 = r1.with_name(stem + "_2.fq.gz")

    print(f"\n===== {species} =====")
    print(f"Lowest original R1 primer detection: {100*fraction:.2f}%")

    for label, path in (("R1", r1), ("R2", r2)):

        starts = Counter()

        with gzip.open(path, "rt") as handle:
            for i, line in enumerate(handle):
                if i % 4 == 1:
                    starts[line.strip().upper()[:16]] += 1

        total = sum(starts.values())

        print(f"\n{label} - most common first 16 nucleotides:")

        for sequence, count in starts.most_common(8):
            print(
                f"{sequence}  "
                f"{100*count/total:.2f}%"
            )
