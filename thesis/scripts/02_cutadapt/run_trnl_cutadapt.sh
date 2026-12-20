#!/usr/bin/env bash
set -euo pipefail

DATA="$HOME/a/samples"
OUTPUT="$HOME/a/analysis_output/trnL/02_cutadapt"
CUTADAPT="$HOME/anaconda3/envs/red_deer/bin/cutadapt"

# trnLc / trnLh primers, 5' -> 3'
FWD="CGAAATCGGTAGACGCTACG"
REV="CCATTGAGTCTCTGCACCTATC"

# Reverse complements of the opposite primers
REV_RC="GATAGGTGCAGAGACTCAATGG"
FWD_RC="CGTAGCGTCTACCGATTTCG"

"$CUTADAPT" --version

for species in Cervus_elaphus Capreolus_capreolus; do

    source="$DATA/$species/Plants_trnLc-trnLh"
    count=0

    while IFS= read -r -d '' r1; do

        r2="${r1%_1.fq.gz}_2.fq.gz"

        if [[ ! -f "$r2" ]]; then
            echo "ERROR: Missing R2 for $r1"
            exit 1
        fi

        filename="$(basename "$r1")"
        stem="${filename%_1.fq.gz}"
        sample="$(basename "$(dirname "$r1")")"

        if [[ "$filename" =~ _([A-Za-z0-9]+)_L[0-9]+_1\.fq\.gz$ ]]; then
            run="${BASH_REMATCH[1]}"
        else
            echo "ERROR: Unexpected filename: $filename"
            exit 1
        fi

        outdir="$OUTPUT/trimmed/$species/$run/$sample"
        reportdir="$OUTPUT/reports/$species/$run/$sample"

        mkdir -p "$outdir" "$reportdir"

        out1="$outdir/${stem}_R1.trimmed.fastq.gz"
        out2="$outdir/${stem}_R2.trimmed.fastq.gz"
        report="$reportdir/${stem}.json"
        log="$reportdir/${stem}.log"

        if [[ -e "$out1" || -e "$out2" || -e "$report" ]]; then
            echo "ERROR: Output already exists for $stem"
            echo "Refusing to overwrite existing results."
            exit 1
        fi

        echo "Processing: $species / $run / $sample"

        "$CUTADAPT" \
            -j 2 \
            -e 0.1 \
            --overlap 16 \
            -a "^${FWD}...${REV_RC}" \
            -A "^${REV}...${FWD_RC}" \
            --discard-untrimmed \
            --pair-filter=any \
            --minimum-length 1 \
            --json "$report" \
            -o "$out1" \
            -p "$out2" \
            "$r1" "$r2" \
            > "$log" 2>&1

        ((count+=1))

    done < <(
        find "$source" -mindepth 2 -maxdepth 2 \
            -type f -name '*_1.fq.gz' -print0 | sort -z
    )

    if [[ "$count" -ne 20 ]]; then
        echo "ERROR: Expected 20 FASTQ pairs for $species, found $count"
        exit 1
    fi

    echo "Completed $species: $count FASTQ pairs"
done

echo
echo "SUCCESS: All 40 trnL FASTQ pairs processed."
