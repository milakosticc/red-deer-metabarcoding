from pathlib import Path
from collections import defaultdict
import json

BASE = Path.home() / "a/analysis_output/trnL/02_cutadapt"
REPORTS = BASE / "reports"
TRIMMED = BASE / "trimmed"

reports = sorted(REPORTS.rglob("*.json"))

if len(reports) != 40:
    raise RuntimeError(f"Expected 40 reports, found {len(reports)}")

groups = defaultdict(lambda: {
    "files": 0, "input": 0, "output": 0,
    "untrimmed": 0, "too_short": 0,
    "r1_5": 0, "r1_3": 0,
    "r2_5": 0, "r2_3": 0,
    "bp_r1": 0, "bp_r2": 0,
})

for report in reports:
    relative = report.relative_to(REPORTS)
    species, run, sample = relative.parts[:3]
    stem = report.stem

    outdir = TRIMMED / species / run / sample
    r1 = outdir / f"{stem}_R1.trimmed.fastq.gz"
    r2 = outdir / f"{stem}_R2.trimmed.fastq.gz"

    if not r1.is_file() or not r2.is_file():
        raise FileNotFoundError(f"Missing trimmed files for {stem}")

    data = json.loads(report.read_text())
    counts = data["read_counts"]
    bp = data["basepair_counts"]

    r1_adapter = data["adapters_read1"][0]
    r2_adapter = data["adapters_read2"][0]

    group = groups[(species, run)]
    group["files"] += 1
    group["input"] += counts["input"]
    group["output"] += counts["output"]
    group["untrimmed"] += counts["filtered"].get("discard_untrimmed") or 0
    group["too_short"] += counts["filtered"].get("too_short") or 0

    group["r1_5"] += r1_adapter["five_prime_end"]["matches"]
    group["r1_3"] += r1_adapter["three_prime_end"]["matches"]
    group["r2_5"] += r2_adapter["five_prime_end"]["matches"]
    group["r2_3"] += r2_adapter["three_prime_end"]["matches"]

    group["bp_r1"] += bp["output_read1"]
    group["bp_r2"] += bp["output_read2"]

    total = counts["input"]
    written = counts["output"]

    if total != written + sum(
        value or 0 for value in counts["filtered"].values()
    ):
        raise RuntimeError(f"Read count mismatch: {stem}")

grand_input = grand_output = 0

for (species, run), g in sorted(groups.items()):
    n = g["input"]
    kept = g["output"]

    grand_input += n
    grand_output += kept

    print(f"\n===== {species} / {run} =====")
    print(f"FASTQ pairs: {g['files']}")
    print(f"Input read pairs: {n}")
    print(f"Retained read pairs: {kept} ({kept/n*100:.2f}%)")
    print(f"Discarded without required primer: {g['untrimmed']}")
    print(f"Discarded due to length: {g['too_short']}")

    for key, label in (
        ("r1_5", "R1 5' primer"),
        ("r1_3", "R1 3' opposite primer"),
        ("r2_5", "R2 5' primer"),
        ("r2_3", "R2 3' opposite primer"),
    ):
        print(f"{label}: {g[key]/n*100:.2f}%")

    if kept:
        print(f"Mean trimmed R1 length: {g['bp_r1']/kept:.1f} bp")
        print(f"Mean trimmed R2 length: {g['bp_r2']/kept:.1f} bp")

print("\n===== TOTAL =====")
print(f"Reports checked: {len(reports)}")
print(f"Input pairs: {grand_input}")
print(f"Retained pairs: {grand_output}")
print(f"Overall retention: {grand_output/grand_input*100:.2f}%")
