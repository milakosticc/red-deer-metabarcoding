import csv
from pathlib import Path

base = Path("/home/mila/aapraksa/samples/working/Fungi_ITS")
testdir = base / "truncation_tests" / "T180"
finaldir = testdir / "final"

euk_file = testdir / "EUKARYOME_sintax_0.8.tsv"
table_file = finaldir / "T180_uncross2_ASV_abundance.tsv"
fasta_file = testdir / "nonchim_ASVs.fasta"

out_table = finaldir / "T180_target_fungi_ASV_abundance.tsv"
out_fasta = finaldir / "T180_target_fungi_ASVs_with_size.fasta"
out_summary = finaldir / "T180_target_fungi_summary.txt"

# -------------------------
# EUKARYOME target fungi
# -------------------------

target = set()

with open(euk_file, encoding="utf-8") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")

        if not p:
            continue

        asv = p[0]
        accepted = p[3] if len(p) >= 4 else ""

        if accepted.startswith("d:Fungi"):
            target.add(asv)

# -------------------------
# Abundance table
# -------------------------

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

target_cols = [
    x for x in asv_cols
    if x in target and totals[x] > 0
]

# -------------------------
# Final target abundance table
# -------------------------

with open(out_table, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=["Sample"] + target_cols,
        delimiter="\t"
    )

    writer.writeheader()

    for row in rows:
        writer.writerow({
            x: row[x]
            for x in ["Sample"] + target_cols
        })

# -------------------------
# Read FASTA
# -------------------------

seqs = {}
current = None

with open(fasta_file, encoding="utf-8") as f:
    for line in f:
        line = line.strip()

        if line.startswith(">"):
            current = line[1:].split()[0]
            seqs[current] = ""
        elif current:
            seqs[current] += line

# -------------------------
# FASTA with abundance
# -------------------------

written = 0

with open(out_fasta, "w", encoding="utf-8") as out:

    for asv in target_cols:

        if asv not in seqs:
            raise ValueError(
                f"{asv} missing from FASTA"
            )

        out.write(
            f">{asv};size={totals[asv]};\n"
        )
        out.write(seqs[asv] + "\n")

        written += 1

target_reads = sum(totals[x] for x in target_cols)

with open(out_summary, "w", encoding="utf-8") as f:

    f.write("LIB3 T180 FINAL TARGET FUNGI\n")
    f.write(f"Samples: {len(rows)}\n")
    f.write(f"Target fungal ASVs: {written}\n")
    f.write(f"Target fungal reads: {target_reads}\n")

print("=== LIB3 T180 FINAL TARGET FUNGI ===")
print("Samples:", len(rows))
print("Target fungal ASVs:", written)
print("Target fungal reads:", target_reads)
print("FASTA:", out_fasta)
print("Table:", out_table)
