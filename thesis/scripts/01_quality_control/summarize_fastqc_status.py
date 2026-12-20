from pathlib import Path
from collections import Counter, defaultdict
from zipfile import ZipFile
import re

BASE = Path.home() / "a" / "analysis_output"

SPECIES = ["Cervus_elaphus", "Capreolus_capreolus"]
MARKERS = ["ITS2", "trnL"]

MODULES = [
    "Per base sequence quality",
    "Per sequence quality scores",
    "Per base sequence content",
    "Sequence Duplication Levels",
]

for species in SPECIES:
    for marker in MARKERS:

        folder = BASE / marker / "01_raw_qc" / species / "fastqc"
        archives = sorted(folder.glob("*_fastqc.zip"))

        counts = defaultdict(Counter)
        failures = Counter()

        for archive in archives:
            with ZipFile(archive) as z:
                summary_files = [
                    name for name in z.namelist()
                    if name.endswith("/summary.txt")
                ]

                if len(summary_files) != 1:
                    raise ValueError(f"Invalid FastQC archive: {archive}")

                content = z.read(summary_files[0]).decode("utf-8")

            for line in content.splitlines():
                fields = line.split("\t")

                if len(fields) < 3:
                    continue

                status, module, filename = fields[:3]

                if module in MODULES:
                    counts[module][status] += 1

                if module == "Per base sequence quality" and status == "FAIL":
                    match = re.search(
                        r"_([A-Za-z0-9]+)_L\d+_([12])\.f(?:ast)?q\.gz$",
                        filename
                    )

                    if match:
                        run, read = match.groups()
                        failures[(run, f"R{read}")] += 1
                    else:
                        failures[("unidentified", "unknown")] += 1

        print(f"\n===== {species} / {marker} =====")
        print(f"FastQC reports: {len(archives)}")

        for module in MODULES:
            c = counts[module]
            print(
                f"{module}: "
                f"PASS={c['PASS']}, "
                f"WARN={c['WARN']}, "
                f"FAIL={c['FAIL']}"
            )

        print("Per-base quality failures by run/read:")
        if failures:
            for (run, read), count in sorted(failures.items()):
                print(f"  {run} / {read}: {count}")
        else:
            print("  None")
