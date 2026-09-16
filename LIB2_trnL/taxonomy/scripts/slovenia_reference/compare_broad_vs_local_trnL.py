#!/usr/bin/env python3

from collections import Counter

broad_file = "taxonomy/otu_97/LIB2_OTU97_SINTAX_0.8.tsv"
local_file = "taxonomy/otu_97/slovenia_trnL/LIB2_OTU97_Slovenia_trnL_sintax_0.8.tsv"

rank_order = {
    "Unclassified": 0,
    "Kingdom": 1,
    "Phylum": 2,
    "Class": 3,
    "Order": 4,
    "Family": 5,
    "Genus": 6,
    "Species": 7
}


def read_sintax(path):
    data = {}

    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")

            query = parts[0]
            otu = query.split("|")[0]

            accepted = parts[3] if len(parts) > 3 else ""

            data[otu] = accepted

    return data


def parse_taxonomy(tax):
    result = {}

    if not tax:
        return result

    for item in tax.split(","):
        if ":" in item:
            rank, value = item.split(":", 1)
            result[rank] = value

    return result


def deepest_level(tax):
    parsed = parse_taxonomy(tax)

    ranks = [
        ("s", "Species"),
        ("g", "Genus"),
        ("f", "Family"),
        ("o", "Order"),
        ("c", "Class"),
        ("p", "Phylum"),
        ("k", "Kingdom")
    ]

    for code, name in ranks:
        if code in parsed:
            return name

    return "Unclassified"


broad = read_sintax(broad_file)
local = read_sintax(local_file)

broad_levels = Counter()
local_levels = Counter()

broad_genera = set()
local_genera = set()

broad_species = set()
local_species = set()

identical = 0
changed = 0

local_deeper = 0
same_depth = 0
local_shallower = 0

changes = []


for otu in sorted(broad):

    old = broad[otu]
    new = local.get(otu, "")

    old_level = deepest_level(old)
    new_level = deepest_level(new)

    broad_levels[old_level] += 1
    local_levels[new_level] += 1

    old_tax = parse_taxonomy(old)
    new_tax = parse_taxonomy(new)

    if "g" in old_tax:
        broad_genera.add(old_tax["g"])

    if "g" in new_tax:
        local_genera.add(new_tax["g"])

    if "s" in old_tax:
        broad_species.add(old_tax["s"])

    if "s" in new_tax:
        local_species.add(new_tax["s"])

    if old == new:
        identical += 1
    else:
        changed += 1
        changes.append(
            (otu, old_level, new_level, old, new)
        )

    if rank_order[new_level] > rank_order[old_level]:
        local_deeper += 1

    elif rank_order[new_level] == rank_order[old_level]:
        same_depth += 1

    else:
        local_shallower += 1


print("=== BROAD vs SLOVENIA-LOCAL trnL ===")
print(f"OTUs compared:                 {len(broad)}")
print(f"Identical accepted taxonomy:   {identical}")
print(f"Changed accepted taxonomy:     {changed}")

print()
print("=== TAXONOMIC RESOLUTION ===")
print(f"Local database deeper:         {local_deeper}")
print(f"Same deepest level:            {same_depth}")
print(f"Local database shallower:      {local_shallower}")

print()
print("=== BROAD DATABASE ===")
for rank in [
    "Species", "Genus", "Family", "Order",
    "Class", "Phylum", "Kingdom", "Unclassified"
]:
    print(f"{rank}: {broad_levels[rank]}")

print(f"Unique accepted genera:  {len(broad_genera)}")
print(f"Unique accepted species: {len(broad_species)}")

print()
print("=== SLOVENIA-LOCAL DATABASE ===")
for rank in [
    "Species", "Genus", "Family", "Order",
    "Class", "Phylum", "Kingdom", "Unclassified"
]:
    print(f"{rank}: {local_levels[rank]}")

print(f"Unique accepted genera:  {len(local_genera)}")
print(f"Unique accepted species: {len(local_species)}")

print()
print("=== CHANGED OTUs ===")

for otu, old_level, new_level, old, new in changes:

    print()
    print(otu)
    print(f"  BROAD [{old_level}]: {old}")
    print(f"  LOCAL [{new_level}]: {new}")
