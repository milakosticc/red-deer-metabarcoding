from pathlib import Path
from collections import defaultdict
import subprocess
import json
import re

DATA = Path.home() / "a/samples"
OUTPUT = Path.home() / "a/analysis_output/ITS2/02_cutadapt/diagnostics"
CUTADAPT = Path.home() / "anaconda3/envs/red_deer/bin/cutadapt"

FWD = "ATGCGATACTTGGTGTGAAT"
REV = "GACGCTTCTCCAGACTACAAT"

SPECIES = ["Cervus_elaphus", "Capreolus_capreolus"]

for species in SPECIES:
    root = DATA / species / "Plants_ITS"
    output_dir = OUTPUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    stats = defaultdict(lambda: [0, 0, 0, 0])

    for r1 in sorted(root.glob("*/*_1.fq.gz")):

        r2 = r1.with_name(
            r1.name.replace("_1.fq.gz", "_2.fq.gz")
        )

        if not r2.is_file():
            raise FileNotFoundError(r2)

        match = re.search(
            r"_([A-Za-z0-9]+)_L\d+_1\.fq\.gz$",
            r1.name
        )

        if not match:
            raise ValueError(f"Unexpected filename: {r1.name}")

        run = match.group(1)

        report = output_dir / (
            r1.name.removesuffix("_1.fq.gz") + ".json"
        )

        command = [
            str(CUTADAPT),
            "-g", "^" + FWD,
            "-G", "^" + REV,
            "--action=none",
            "--json", str(report),
            "-o", "/dev/null",
            "-p", "/dev/null",
            str(r1),
            str(r2)
        ]

        subprocess.run(
            command,
            check=True,
            stdout=subprocess.DEVNULL
        )

        result = json.loads(report.read_text())
        counts = result["read_counts"]

        total = counts["input"]
        matched_r1 = counts["read1_with_adapter"] or 0
        matched_r2 = counts["read2_with_adapter"] or 0

        stats[run][0] += 1
        stats[run][1] += total
        stats[run][2] += matched_r1
        stats[run][3] += matched_r2

    print(f"\n===== {species} / ITS2 =====")

    for run, values in sorted(stats.items()):
        samples, total, r1_matches, r2_matches = values

        print(f"\nSequencing run: {run}")
        print(f"FASTQ pairs tested: {samples}")
        print(f"Read pairs examined: {total}")

        if total:
            print(f"R1 primer detected: {100*r1_matches/total:.2f}%")
            print(f"R2 primer detected: {100*r2_matches/total:.2f}%")
