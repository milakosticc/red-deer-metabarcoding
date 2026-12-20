from pathlib import Path
from collections import defaultdict
import subprocess
import json
import re

HOME = Path.home()
DATA = HOME / "a/samples"
OUTPUT = HOME / "a/analysis_output/trnL/02_cutadapt/readthrough"
CUTADAPT = HOME / "anaconda3/envs/red_deer/bin/cutadapt"

FWD = "CGAAATCGGTAGACGCTACG"
REV = "CCATTGAGTCTCTGCACCTATC"

def reverse_complement(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]

R1_3PRIME = reverse_complement(REV)
R2_3PRIME = reverse_complement(FWD)

for species in ("Cervus_elaphus", "Capreolus_capreolus"):

    source = DATA / species / "Plants_trnLc-trnLh"
    destination = OUTPUT / species
    destination.mkdir(parents=True, exist_ok=True)

    stats = defaultdict(lambda: [0, 0, 0, 0])

    for r1 in sorted(source.glob("*/*_1.fq.gz")):

        r2 = r1.with_name(r1.name.replace("_1.fq.gz", "_2.fq.gz"))

        if not r2.is_file():
            raise FileNotFoundError(r2)

        match = re.search(r"_([A-Za-z0-9]+)_L\d+_1\.fq\.gz$", r1.name)

        if not match:
            raise ValueError(f"Unexpected filename: {r1.name}")

        run = match.group(1)
        stem = r1.name.removesuffix("_1.fq.gz")
        report = destination / f"{stem}.json"

        subprocess.run([
            str(CUTADAPT),
            "-a", R1_3PRIME,
            "-A", R2_3PRIME,
            "--overlap", "16",
            "--action=none",
            "--json", str(report),
            "-o", "/dev/null",
            "-p", "/dev/null",
            str(r1), str(r2)
        ], check=True, stdout=subprocess.DEVNULL)

        counts = json.loads(report.read_text())["read_counts"]

        total = counts["input"]
        matched_r1 = counts["read1_with_adapter"] or 0
        matched_r2 = counts["read2_with_adapter"] or 0

        stats[run][0] += 1
        stats[run][1] += total
        stats[run][2] += matched_r1
        stats[run][3] += matched_r2

    print(f"\n===== {species} / trnL read-through =====")

    for run, (files, total, m1, m2) in sorted(stats.items()):
        print(f"\nSequencing run: {run}")
        print(f"FASTQ pairs tested: {files}")
        print(f"Read pairs examined: {total}")
        print(f"R1 opposite primer detected: {100*m1/total:.2f}%")
        print(f"R2 opposite primer detected: {100*m2/total:.2f}%")
