from pathlib import Path
from collections import defaultdict, Counter

DATA = Path.home() / "a" / "samples"

species_list = ["Cervus_elaphus", "Capreolus_capreolus"]
markers = ["Plants_ITS", "Plants_trnLc-trnLh"]

for species in species_list:
    for marker in markers:
        root = DATA / species / marker
        sample_dirs = sorted(p for p in root.iterdir() if p.is_dir())

        expected_pairs = 2 if marker == "Plants_ITS" else 1

        run_counts = Counter()
        incomplete_pairs = 0
        irregular_samples = 0
        mismatched_names = 0
        total_pairs = 0

        for sample_dir in sample_dirs:
            pairs = defaultdict(set)

            for file in sample_dir.iterdir():
                name = file.name

                if name.endswith("_1.fq.gz"):
                    stem = name[:-len("_1.fq.gz")]
                    read = 1
                elif name.endswith("_2.fq.gz"):
                    stem = name[:-len("_2.fq.gz")]
                    read = 2
                else:
                    continue

                if not stem.startswith(sample_dir.name + "_"):
                    mismatched_names += 1

                pairs[stem].add(read)

            if len(pairs) != expected_pairs:
                irregular_samples += 1

            for stem, reads in pairs.items():
                if reads != {1, 2}:
                    incomplete_pairs += 1
                    continue

                total_pairs += 1
                parts = stem.rsplit("_", 2)

                if len(parts) == 3:
                    run_counts[parts[-2]] += 1

        print(f"\n===== {species} / {marker} =====")
        print("Sample folders:", len(sample_dirs))
        print("Complete R1/R2 pairs:", total_pairs)
        print("Incomplete pairs:", incomplete_pairs)
        print("Irregular sample folders:", irregular_samples)
        print("Filename/sample mismatches:", mismatched_names)
        print("Sequencing identifiers:", dict(sorted(run_counts.items())))
