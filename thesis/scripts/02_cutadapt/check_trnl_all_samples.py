from pathlib import Path
from collections import defaultdict
import subprocess
import json
import re

HOME = Path.home()
DATA = HOME / "a/samples"
OUTPUT = HOME / "a/analysis_output/trnL/02_cutadapt/diagnostics"
CUTADAPT = HOME / "anaconda3/envs/red_deer/bin/cutadapt"

FWD = "CGAAATCGGTAGACGCTACG"
REV = "CCATTGAGTCTCTGCACCTATC"

for species in ("Cervus_elaphus", "Capreolus_capreolus"):

    input_dir = DATA / species / "Plants_trnLc-trnLh"
    output_dir = OUTPUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    stats = defaultdict(lambda: [0, 0, 0, 0])
    low_matching = 0

    for r1 in sorted(input_dir.glob("*/*_1.fq.gz")):

        r2 = r1.with_name(r1.name.replace("_1.fq.gz", "_2.fq.gz"))

        if not r2.is_file():
            raise FileNotFoundError(r2)

        match = re.search(r"_([A-Za-z0-9]+)_L\d+_1\.fq\.gz$", r1.name)

        if not match:
            raise ValueError(f"Unexpected filename: {r1.name}")

        run = match.group(1)
        stem = r1.name.removesuffix("_1.fq.gz")
        report = output_dir / f"{stem}.json"

        subprocess.run([
            str(CUTADAPT),
            "-g", "^" + FWD,
            "-G", "^" + REV,
            "--action=none",
            "--json", str(report),
            "-o", "/dev/null",
            "-p", "/dev/null",
            str(r1), str(r2)
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        counts = json.loads(report.read_text())["read_counts"]

        total = counts["input"]
        m1 = counts["read1_with_adapter"] or 0
        m2 = counts["read2_with_adapter"] or 0

        stats[run][0] += 1
        stats[run][1] += total
        stats[run][2] += m1
        stats[run][3] += m2

        if total and m1 / total < 0.95:
            low_matching += 1

    print(f"\n===== {species} / trnL =====")

    for run, (samples, total, m1, m2) in sorted(stats.items()):

        print(f"\nSequencing run: {run}")
        print(f"FASTQ pairs: {samples}")
        print(f"Read pairs: {total}")
        print(f"R1 primer detected: {100*m1/total:.2f}%")
        print(f"R2 primer detected: {100*m2/total:.2f}%")

    print(f"\nFASTQ pairs below 95% R1 detection: {low_matching}")
