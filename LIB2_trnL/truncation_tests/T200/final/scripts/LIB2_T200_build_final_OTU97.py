import csv
import re
from pathlib import Path

base = Path("/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh")
final = base / "truncation_tests" / "T200" / "final"

uc_file = final / "T200_OTU97_clusters.uc"
asv_table = final / "T200_uncross2_ASV_abundance.tsv"
centroids_in = final / "T200_OTU97_centroids_raw.fasta"

mapping_out = final / "T200_ASV_to_OTU97.tsv"
table_out = final / "T200_OTU97_abundance_counts.tsv"
centroids_out = final / "T200_OTU97_centroids.fasta"

def clean_id(x):
    return re.sub(r";size=\d+;?$", "", x)

cluster_to_otu = {}
asv_to_otu = {}
centroid_to_otu = {}

with open(uc_file, encoding="utf-8") as f:
    for line in f:
        if not line.strip():
            continue

        p = line.rstrip("\n").split("\t")

        if p[0] not in {"S", "H"}:
            continue

        cluster = int(p[1])

        if cluster not in cluster_to_otu:
            cluster_to_otu[cluster] = f"OTU{cluster + 1}"

        otu = cluster_to_otu[cluster]
        asv = clean_id(p[8])

        asv_to_otu[asv] = otu

        if p[0] == "S":
            centroid_to_otu[asv] = otu

with open(mapping_out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["ASV_ID", "OTU_ID"])

    for asv in sorted(
        asv_to_otu,
        key=lambda x: int(x.replace("ASV", ""))
    ):
        w.writerow([asv, asv_to_otu[asv]])

with open(asv_table, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    rows = list(reader)
    fields = reader.fieldnames

asv_cols = [x for x in fields if x != "Sample"]

otus = sorted(
    set(asv_to_otu.values()),
    key=lambda x: int(x.replace("OTU", ""))
)

grand_total = 0

with open(table_out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Sample"] + otus)

    for row in rows:
        counts = {otu: 0 for otu in otus}

        for asv in asv_cols:
            n = int(float(row.get(asv, 0) or 0))
            counts[asv_to_otu[asv]] += n

        grand_total += sum(counts.values())

        w.writerow(
            [row["Sample"]] +
            [counts[x] for x in otus]
        )

written = 0

with open(centroids_in, encoding="utf-8") as inp, \
     open(centroids_out, "w", encoding="utf-8") as out:

    for line in inp:
        if line.startswith(">"):
            raw = line[1:].strip().split()[0]
            asv = clean_id(raw)

            otu = centroid_to_otu[asv]

            out.write(f">{otu}|centroid={asv}\n")
            written += 1
        else:
            out.write(line)

print("=== LIB2 T200 FINAL OTU97 ===")
print("ASVs mapped:", len(asv_to_otu))
print("OTUs:", len(otus))
print("Representative sequences:", written)
print("Samples:", len(rows))
print("Total reads:", grand_total)
print("Expected reads: 202877")
print("Read-total match:", grand_total == 202877)
print("OTU/centroid match:", len(otus) == written)
