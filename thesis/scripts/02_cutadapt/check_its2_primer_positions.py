from pathlib import Path
import json
import subprocess

HOME = Path.home()
DATA = HOME / "a/samples"
REPORTS = HOME / "a/analysis_output/ITS2/02_cutadapt/diagnostics"
OUTPUT = HOME / "a/analysis_output/ITS2/02_cutadapt/position_tests"

CUTADAPT = HOME / "anaconda3/envs/red_deer/bin/cutadapt"

FWD = "ATGCGATACTTGGTGTGAAT"
REV = "GACGCTTCTCCAGACTACAAT"

for species in ("Cervus_elaphus", "Capreolus_capreolus"):

    input_dir = DATA / species / "Plants_ITS"
    report_dir = REPORTS / species
    output_dir = OUTPUT / species

    output_dir.mkdir(parents=True, exist_ok=True)

    files = {
        p.name.removesuffix("_1.fq.gz"): p
        for p in input_dir.glob("*/*_1.fq.gz")
    }

    print(f"\n===== {species} =====")

    tested = 0

    for report in sorted(report_dir.glob("*.json")):

        stem = report.stem

        if "_HKYN7DRX7_" not in stem:
            continue

        original = json.loads(report.read_text())
        counts = original["read_counts"]

        total = counts["input"]
        original_r1 = counts["read1_with_adapter"] or 0
        original_r2 = counts["read2_with_adapter"] or 0

        if total == 0 or original_r1 / total >= 0.90:
            continue

        r1 = files[stem]
        r2 = r1.with_name(stem + "_2.fq.gz")

        if not r2.is_file():
            raise FileNotFoundError(r2)

        new_report = output_dir / (stem + ".json")

        command = [
            str(CUTADAPT),
            "-g", FWD,
            "-G", REV,
            "--overlap", "16",
            "--action=none",
            "--json", str(new_report),
            "-o", "/dev/null",
            "-p", "/dev/null",
            str(r1),
            str(r2)
        ]

        subprocess.run(
            command,
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL
        )

        new = json.loads(new_report.read_text())["read_counts"]

        new_r1 = new["read1_with_adapter"] or 0
        new_r2 = new["read2_with_adapter"] or 0

        tested += 1

        print(f"\nProblematic FASTQ pair #{tested}")
        print(f"Reads examined: {total}")
        print(f"Original R1 matching: {100 * original_r1 / total:.2f}%")
        print(f"Unanchored R1 matching: {100 * new_r1 / total:.2f}%")
        print(f"Original R2 matching: {100 * original_r2 / total:.2f}%")
        print(f"Unanchored R2 matching: {100 * new_r2 / total:.2f}%")

    print(f"\nTotal problematic FASTQ pairs tested: {tested}")
