import csv
from pathlib import Path

base = Path("/home/mila/aapraksa/samples/working/Fungi_ITS")
final = base / "truncation_tests" / "T180" / "final"

sintax_file = final / "T180_OTU97_UNITE_sintax_0.8.tsv"
out_file = final / "T180_OTU97_taxonomy.tsv"

ranks = {
    "d": "Kingdom",
    "k": "Kingdom",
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

        # OTU1|centroid=ASV...
        otu = otu_raw.split("|")[0]

        accepted = p[3] if len(p) >= 4 else ""

        taxonomy = {
            rank: ""
            for rank in rank_order
        }

        if accepted:

            for item in accepted.split(","):

                if ":" not in item:
                    continue

                prefix, value = item.split(":", 1)

                if prefix in ranks:
                    taxonomy[ranks[prefix]] = \
                        value.replace("_", " ")

        deepest = "Unclassified"

        for rank in rank_order:
            if taxonomy[rank]:
                deepest = rank

        rows.append({
            "OTU_ID": otu,
            **taxonomy,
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

print("=== LIB3 T180 TAXONOMY ===")
print("OTUs:", len(rows))
print(
    "Genera assigned:",
    sum(bool(r["Genus"]) for r in rows)
)
print(
    "Unique genera:",
    len({
        r["Genus"]
        for r in rows
        if r["Genus"]
    })
)
print("Output:", out_file)
