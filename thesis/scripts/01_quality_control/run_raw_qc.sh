#!/usr/bin/env bash

set -euo pipefail

# Original data - read only
DATA="$HOME/a/samples"

# Local analysis results
OUTPUT="$HOME/a/analysis_output"

# Software
FASTQC="$HOME/anaconda3/envs/fastqc/bin/fastqc"
MULTIQC="$HOME/anaconda3/envs/thesis-multiqc/bin/multiqc"

# Check software
test -x "$FASTQC" || { echo "FastQC not found"; exit 1; }
test -x "$MULTIQC" || { echo "MultiQC not found"; exit 1; }

# Study species
for species in Cervus_elaphus Capreolus_capreolus; do

    # Molecular markers
    for marker in Plants_ITS Plants_trnLc-trnLh; do

        if [[ "$marker" == "Plants_ITS" ]]; then
            marker_name="ITS2"
        else
            marker_name="trnL"
        fi

        input_dir="$DATA/$species/$marker"

        fastqc_dir="$OUTPUT/$marker_name/01_raw_qc/$species/fastqc"
        multiqc_dir="$OUTPUT/$marker_name/01_raw_qc/$species/multiqc"

        mkdir -p "$fastqc_dir" "$multiqc_dir"

        # Collect original FASTQ files
        mapfile -d '' -t files < <(
            find "$input_dir" -type f \
                \( -name "*.fq.gz" -o -name "*.fastq.gz" \) \
                -print0 | sort -z
        )

        echo
        echo "========================================"
        echo "Species: $species"
        echo "Marker: $marker_name"
        echo "FASTQ files: ${#files[@]}"
        echo "========================================"

        if (( ${#files[@]} == 0 )); then
            echo "ERROR: No FASTQ files found."
            exit 1
        fi

        # Run FastQC
        "$FASTQC" \
            --threads 2 \
            --outdir "$fastqc_dir" \
            "${files[@]}"

        # Generate MultiQC report
        "$MULTIQC" \
            "$fastqc_dir" \
            --outdir "$multiqc_dir" \
            --filename "multiqc_${species}_${marker_name}.html"

        echo "Completed: $species / $marker_name"

    done
done

echo
echo "Raw read quality control completed."
