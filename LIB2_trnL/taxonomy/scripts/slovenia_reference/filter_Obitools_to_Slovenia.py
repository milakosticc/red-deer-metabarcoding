#!/usr/bin/env python3

from pathlib import Path
import re

flora_file = Path(
    "../Plants_ITS/taxonomy/reference/Slovenia_ITS2/"
    "Slovenia_plant_species.txt"
)

reference_file = Path(
    "taxonomy/reference/trnL_CH_2026/"
    "Obitools_trnl_CH_SINTAX.fasta"
)

outdir = Path("taxonomy/reference/Slovenia_trnL")
outdir.mkdir(parents=True, exist_ok=True)

output_fasta = outdir / "Slovenia_Obitools_trnL_SINTAX.fasta"
matched_file = outdir / "matched_species.txt"
missing_file = outdir / "missing_species.txt"

slovenia_species = set()

with open(flora_file) as f:
    for line in f:
        name = line.strip()
        if name:
            slovenia_species.add(name)

print(f"Slovenia whitelist taxa: {len(slovenia_species)}")

matched_species = set()
records_kept = 0
keep = False

with open(reference_file) as inp, open(output_fasta, "w") as out:
    for line in inp:

        if line.startswith(">"):

            match = re.search(r"s:([^,;]+)", line)
            keep = False

            if match:
                species = match.group(1).replace("_", " ").strip()

                if species in slovenia_species:
                    keep = True
                    matched_species.add(species)
                    records_kept += 1

            if keep:
                out.write(line)

        elif keep:
            out.write(line)

missing_species = slovenia_species - matched_species

with open(matched_file, "w") as f:
    for species in sorted(matched_species):
        f.write(species + "\n")

with open(missing_file, "w") as f:
    for species in sorted(missing_species):
        f.write(species + "\n")

print()
print("=== SLOVENIA trnL DATABASE COMPLETE ===")
print(f"Slovenia taxa:       {len(slovenia_species)}")
print(f"Matched taxa:        {len(matched_species)}")
print(f"Unmatched taxa:      {len(missing_species)}")
print(f"Reference sequences: {records_kept}")
print()
print(f"FASTA:   {output_fasta}")
print(f"Matched: {matched_file}")
print(f"Missing: {missing_file}")
