import csv
import re
from pathlib import Path

base = Path("/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh")
testdir = base / "truncation_tests" / "T200"
finaldir = testdir / "final"

table_file = finaldir / "T200_uncross2_ASV_abundance.tsv"
fasta_file = testdir / "ASVs_with_size.fasta"
out_fasta = finaldir / "T200_final_ASVs_with_size.fasta"

# Read final post-UNCROSS2 abundance
with open(table_file, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    rows = list(reader)
    fields = reader.fieldnames

asv_cols = [x for x in fields if x != "Sample"]

totals = {}

for asv in asv_cols:
    total = 0

    for row in rows:
        try:
            total += int(float(row.get(asv, 0) or 0))
        except ValueError:
            pass

    totals[asv] = total

# Read existing sequences
seqs = {}
current = None

with open(fasta_file, encoding="utf-8") as f:
    for line in f:
        line = line.strip()

        if line.startswith(">"):
            raw = line[1:].split()[0]
            current = re.sub(r";size=\d+;?$", "", raw)
            seqs[current] = ""
        elif current:
            seqs[current] += line

missing = [x for x in asv_cols if x not in seqs]

if missing:
    raise ValueError(f"Missing sequences: {missing[:10]}")

with open(out_fasta, "w", encoding="utf-8") as out:
    for asv in asv_cols:
        out.write(f">{asv};size={totals[asv]};\n")
        out.write(seqs[asv] + "\n")

print("=== LIB2 T200 FINAL OTU INPUT ===")
print("Samples:", len(rows))
print("ASVs:", len(asv_cols))
print("Total reads:", sum(totals.values()))
print("Expected reads: 202877")
print("Read-total match:", sum(totals.values()) == 202877)
print("Output:", out_fasta)
