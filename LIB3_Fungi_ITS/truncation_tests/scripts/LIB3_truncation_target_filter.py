import csv
import sys

if len(sys.argv) != 2:
    raise SystemExit(
        "Usage: python LIB3_truncation_target_filter.py <testdir>"
    )

testdir = sys.argv[1]

euk_file = f"{testdir}/EUKARYOME_sintax_0.8.tsv"
table_file = f"{testdir}/nonchim_ASV_abundance.tsv"
fasta_file = f"{testdir}/nonchim_ASVs.fasta"

out_fasta = f"{testdir}/target_fungi_ASVs_with_size.fasta"
out_summary = f"{testdir}/target_fungi_summary.tsv"

# -----------------------------------
# Read EUKARYOME classification
# -----------------------------------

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

# -----------------------------------
# Read abundance table
# -----------------------------------

with open(table_file, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    rows = list(reader)
    fields = reader.fieldnames

asv_cols = [
    x for x in fields
    if x != "Sample"
]

totals = {}

for asv in asv_cols:
    total = 0

    for row in rows:
        try:
            total += int(float(row.get(asv, 0) or 0))
        except ValueError:
            pass

    totals[asv] = total

target_reads = sum(
    totals[a]
    for a in target
    if a in totals
)

# -----------------------------------
# Write fungal FASTA with sizes
# -----------------------------------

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

written = 0

with open(out_fasta, "w", encoding="utf-8") as out:
    for asv in target:
        if asv not in seqs:
            continue
        if asv not in totals:
            continue

        out.write(
            f">{asv};size={totals[asv]};\n"
        )
        out.write(seqs[asv] + "\n")
        written += 1

with open(out_summary, "w", encoding="utf-8") as f:
    f.write(
        "Target_fungal_ASVs\tTarget_fungal_reads\n"
    )
    f.write(
        f"{written}\t{target_reads}\n"
    )

print("Target fungal ASVs:", written)
print("Target fungal reads:", target_reads)
