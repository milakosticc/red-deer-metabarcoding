from pathlib import Path
from zipfile import ZipFile

BASE = Path.home() / "a/analysis_output/trnL/03_post_cutadapt_qc"

for species in ("Cervus_elaphus", "Capreolus_capreolus"):
    folder = BASE / species / "fastqc"
    reports = sorted(folder.glob("*_fastqc.zip"))

    if len(reports) != 40:
        raise RuntimeError(
            f"Expected 40 FastQC reports for {species}, found {len(reports)}"
        )

    findings = []

    for report in reports:
        with ZipFile(report) as archive:
            name = next(
                n for n in archive.namelist()
                if n.endswith("/fastqc_data.txt")
            )
            lines = archive.read(name).decode().splitlines()

        inside = False
        adapters = []

        for line in lines:
            if line.startswith(">>Adapter Content"):
                inside = True
                continue

            if not inside:
                continue

            if line.startswith(">>END_MODULE"):
                break

            if line.startswith("#Position"):
                adapters = line.split("\t")[1:]
                continue

            if not line or line.startswith("#"):
                continue

            values = line.split("\t")[1:]

            for adapter, value in zip(adapters, values):
                findings.append((
                    float(value),
                    report.name.removesuffix("_fastqc.zip"),
                    adapter
                ))

    print(f"\n===== {species} =====")
    print(f"FastQC reports examined: {len(reports)}")
    print("Five highest adapter detections:")

    for percent, sample, adapter in sorted(
        findings, reverse=True
    )[:5]:
        print(f"{percent:.2f}% | {adapter} | {sample}")
