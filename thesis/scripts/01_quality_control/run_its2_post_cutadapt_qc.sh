#!/usr/bin/env bash
set -euo pipefail

# Post-Cutadapt quality control for plant ITS2.
# Only primer-matched paired-end reads are analysed.
# Original FASTQ files remain unchanged.

FASTQC="$HOME/anaconda3/envs/fastqc/bin/fastqc"
MULTIQC="$HOME/anaconda3/envs/thesis-multiqc/bin/multiqc"

INPUT="$HOME/a/analysis_output/ITS2/02_cutadapt/matched"
OUTPUT="$HOME/a/analysis_output/ITS2/03_post_cutadapt_qc"

# Check software availability.
for program in "$FASTQC" "$MULTIQC"; do
    if [[ ! -x "$program" ]]; then
        echo "ERROR: Program not found: $program"
        exit 1
    fi
done

echo "===== SOFTWARE VERSIONS ====="
"$FASTQC" --version
"$MULTIQC" --version

# Validate inputs and ensure we will not overwrite previous QC.
for species in Cervus_elaphus Capreolus_capreolus; do

    source="$INPUT/$species"
    destination="$OUTPUT/$species"

    if [[ ! -d "$source" ]]; then
        echo "ERROR: Missing directory: $source"
        exit 1
    fi

    mapfile -d '' -t files < <(
        find "$source" -type f \
            -name '*_R[12].trimmed.fastq.gz' \
            -print0 | sort -z
    )

    if [[ "${#files[@]}" -ne 64 ]]; then
        echo "ERROR: Expected 64 FASTQ files for $species."
        echo "Found: ${#files[@]}"
        exit 1
    fi

    if [[ -e "$destination/fastqc.log" ]] || \
       [[ -d "$destination/fastqc" ]] || \
       [[ -e "$destination/multiqc_v1.35/multiqc_report.html" ]]; then
        echo "ERROR: Existing QC output for $species."
        echo "Refusing to overwrite previous results."
        exit 1
    fi

    echo "$species: 64 FASTQ files verified"
done

# Process both species independently.
for species in Cervus_elaphus Capreolus_capreolus; do

    source="$INPUT/$species"
    destination="$OUTPUT/$species"

    mkdir -p "$destination/fastqc"
    mkdir -p "$destination/multiqc_v1.35"

    mapfile -d '' -t files < <(
        find "$source" -type f \
            -name '*_R[12].trimmed.fastq.gz' \
            -print0 | sort -z
    )

    echo
    echo "=================================="
    echo "Species: $species"
    echo "FASTQ files: ${#files[@]}"
    echo "=================================="

    echo "Running FastQC..."

    "$FASTQC" \
        --threads 2 \
        --noextract \
        --outdir "$destination/fastqc" \
        "${files[@]}" \
        > "$destination/fastqc.log" 2>&1

    zip_count=$(
        find "$destination/fastqc" -maxdepth 1 \
            -type f -name '*_fastqc.zip' | wc -l
    )

    if [[ "$zip_count" -ne 64 ]]; then
        echo "ERROR: Expected 64 FastQC reports."
        echo "Found: $zip_count"
        exit 1
    fi

    echo "FastQC completed: $zip_count reports"
    echo "Running MultiQC..."

    "$MULTIQC" \
        "$destination/fastqc" \
        --module fastqc \
        --outdir "$destination/multiqc_v1.35" \
        --filename multiqc_report.html \
        > "$destination/multiqc.log" 2>&1

    if [[ ! -s "$destination/multiqc_v1.35/multiqc_report.html" ]]; then
        echo "ERROR: MultiQC report was not generated."
        exit 1
    fi

    echo "MultiQC completed for $species"
done

echo
echo "SUCCESS: ITS2 post-Cutadapt QC completed for both species."
