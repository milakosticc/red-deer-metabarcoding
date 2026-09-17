import csv
from pathlib import Path

base = Path("/home/mila/aapraksa/samples/working/Plants_ITS")

sintax_file = (
    base /
    "taxonomy/otu_97/slovenia_bold_ncbi/"
    "LIB1_OTU97_Slovenia_BOLD_NCBI_sintax_0.8.tsv"
)

out_file = (
    base /
    "taxonomy/otu_97/slovenia_bold_ncbi/"
    "LIB1_OTU97_final_taxonomy.tsv"
)

rank_map = {
    "k": "Kingdom",
    "d": "Kingdom",
    "p": "Phylum",
    "c": "Class",
    "o": "Order",
    "f": "Family",
    "g": "Genus",
    "s": "Species"
}

rank_order = [
    "Kingdom",
    "Phylum",
    "Class",
    "Order",
    "Family",
    "Genus",
    "Species"
]

rows = []

with open(sintax_file, encoding="utf-8") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")

        otu_raw = p[0]
        otu = otu_raw.split("|")[0]

        accepted = p[3] if len(p) >= 4 else ""

        tax = {rank: "" for rank in rank_order}

        if accepted:
            for item in accepted.split(","):
                if ":" not in item:
                    continue

                prefix, value = item.split(":", 1)

                if prefix in rank_map:
                    tax[rank_map[prefix]] = value.replace("_", " ")

        deepest = "Unclassified"

        for rank in rank_order:
            if tax[rank]:
                deepest = rank

        rows.append({
            "OTU_ID": otu,
            **tax,
            "Deepest_Rank": deepest
        })

with open(out_file, "w", newline="", encoding="utf-8") as f:
    fields = [
        "OTU_ID",
        "Kingdom",
        "Phylum",
        "Class",
        "Order",
        "Family",
        "Genus",
        "Species",
        "Deepest_Rank"
    ]

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)

unique_genera = {
    r["Genus"]
    for r in rows
    if r["Genus"]
}

print("=== LIB1 FINAL BOLD+NCBI TAXONOMY ===")
print("OTUs:", len(rows))
print(
    "OTUs with genus assignment:",
    sum(bool(r["Genus"]) for r in rows)
)
print("Unique genera:", len(unique_genera))
print("Output:", out_file)
