#!/usr/bin/env bash
set -euo pipefail

# ITS2 primer removal for both deer species.
# Keep primer-matched pairs for downstream DADA2.
# Preserve unmatched pairs locally for contamination assessment.

DATA="$HOME/a/samples"
OUT="$HOME/a/analysis_output/ITS2/02_cutadapt"
CUTADAPT="$HOME/anaconda3/envs/red_deer/bin/cutadapt"

# ITS.S2F / ITS.S3R
FWD="ATGCGATACTTGGTGTGAAT"
REV="GACGCTTCTCCAGACTACAAT"

# Reverse complements for optional 3' primer removal
REV_RC="ATTGTAGTCTGGAGAAGCGTC"
FWD_RC="ATTCACACCAAGTATCGCAT"

"$CUTADAPT" --version

total=0

for species in Cervus_elaphus Capreolus_capreolus; do

    source="$DATA/$species/Plants_ITS"
    count=0

    [[ -d "$source" ]] || {
        echo "ERROR: Missing directory $source"
        exit 1
    }

    while IFS= read -r -d '' r1; do

        r2="${r1%_1.fq.gz}_2.fq.gz"

        [[ -f "$r2" ]] || {
            echo "ERROR: Missing R2 for $r1"
            exit 1
        }

        filename="$(basename "$r1")"
        stem="${filename%_1.fq.gz}"
        sample="$(basename "$(dirname "$r1")")"

        if [[ "$filename" =~ _([A-Za-z0-9]+)_L[0-9]+_1\.fq\.gz$ ]]; then
            run="${BASH_REMATCH[1]}"
        else
            echo "ERROR: Cannot identify flowcell: $filename"
            exit 1
        fi

        matched="$OUT/matched/$species/$run/$sample"
        unmatched="$OUT/unmatched/$species/$run/$sample"
        reports="$OUT/reports/$species/$run/$sample"

        mkdir -p "$matched" "$unmatched" "$reports"

        out1="$matched/${stem}_R1.trimmed.fastq.gz"
        out2="$matched/${stem}_R2.trimmed.fastq.gz"

        un1="$unmatched/${stem}_R1.unmatched.fastq.gz"
        un2="$unmatched/${stem}_R2.unmatched.fastq.gz"

        json="$reports/${stem}.json"
        log="$reports/${stem}.log"

        for file in "$out1" "$out2" "$un1" "$un2" "$json" "$log"; do
            if [[ -e "$file" ]]; then
                echo "ERROR: Output already exists: $file"
                exit 1
            fi
        done

        echo "Processing $species / $sample / $run"

        "$CUTADAPT" \
            -j 2 \
            -e 0.1 \
            --overlap 16 \
            -a "^${FWD}...${REV_RC}" \
            -A "^${REV}...${FWD_RC}" \
            --pair-filter=any \
            --untrimmed-output "$un1" \
            --untrimmed-paired-output "$un2" \
            --json "$json" \
            -o "$out1" \
            -p "$out2" \
            "$r1" "$r2" \
            > "$log" 2>&1

        ((count+=1))
        ((total+=1))

    done < <(
        find "$source" -mindepth 2 -maxdepth 2 \
            -type f -name '*_1.fq.gz' -print0 | sort -z
    )

    echo "Completed $species: $count FASTQ pairs"

    if [[ "$count" -ne 32 ]]; then
        echo "ERROR: Expected 32 FASTQ pairs, found $count"
        exit 1
    fi
done

echo "SUCCESS: $total ITS2 FASTQ pairs processed."
