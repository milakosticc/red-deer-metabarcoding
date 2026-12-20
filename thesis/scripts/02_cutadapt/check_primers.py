from pathlib import Path
import subprocess
import json
import re

DATA = Path.home() / "a/samples"
OUTPUT = Path.home() / "a/analysis_output"
CUTADAPT = Path.home() / "anaconda3/envs/red_deer/bin/cutadapt"

PRIMERS = {
    "Plants_ITS": (
        "ITS2",
        "ATGCGATACTTGGTGTGAAT",
        "GACGCTTCTCCAGACTACAAT"
    ),
    "Plants_trnLc-trnLh": (
        "trnL",
        "CGAAATCGGTAGACGCTACG",
        "CCATTGAGTCTCTGCACCTATC"
    )
}

SPECIES = ["Cervus_elaphus", "Capreolus_capreolus"]

if not CUTADAPT.is_file():
    raise FileNotFoundError(CUTADAPT)

for species in SPECIES:
    for marker, (marker_name, forward, reverse) in PRIMERS.items():

        input_dir = DATA / species / marker
        output_dir = OUTPUT / marker_name / "02_cutadapt" / "pilot"
        output_dir.mkdir(parents=True, exist_ok=True)

        # Select one complete R1/R2 pair per sequencing run.
        selected = {}

        for r1 in sorted(input_dir.glob("*/*_1.fq.gz")):

            match = re.search(
                r"_([A-Za-z0-9]+)_L\d+_1\.fq\.gz$",
                r1.name
            )

            if not match:
                raise ValueError(f"Unexpected filename: {r1.name}")

            run = match.group(1)
            r2 = r1.with_name(r1.name[:-8] + "_2.fq.gz")

            if not r2.is_file():
                raise FileNotFoundError(r2)

            selected.setdefault(run, (r1, r2))

        if not selected:
            raise RuntimeError(f"No read pairs found in {input_dir}")

        for run, (r1, r2) in sorted(selected.items()):

            report = output_dir / f"{species}_{run}.cutadapt.json"

            command = [
                str(CUTADAPT),
                "-g", "^" + forward,
                "-G", "^" + reverse,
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

            with open(report) as file:
                result = json.load(file)

            counts = result["read_counts"]

            total = counts["input"]
            matched_r1 = counts["read1_with_adapter"] or 0
            matched_r2 = counts["read2_with_adapter"] or 0

            print(f"\n{species} / {marker_name} / {run}")
            print(f"Read pairs examined: {total}")

            if total:
                print(f"R1 primer detected: {100 * matched_r1 / total:.2f}%")
                print(f"R2 primer detected: {100 * matched_r2 / total:.2f}%")
