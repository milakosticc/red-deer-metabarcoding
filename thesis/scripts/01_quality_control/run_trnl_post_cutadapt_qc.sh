#!/usr/bin/env bash
set -euo pipefail

FASTQC="$HOME/anaconda3/envs/fastqc/bin/fastqc"
MULTIQC="$HOME/anaconda3/envs/thesis-multiqc/bin/multiqc"

INPUT="$HOME/a/analysis_output/trnL/02_cutadapt/trimmed"
OUTPUT="$HOME/a/analysis_output/trnL/03_post_cutadapt_qc"

# Check that the required programs are available.
for program in "$FASTQC" "$MULTIQC"; do
    if [[ ! -x "$program" ]]; then
        echo "ERROR: Program not found: $program"
        exit 1
    fi
done

echo "===== SOFTWARE VERSIONS ====="
"$FASTQC" --version
"$MULTIQC" --version

for species in Cervus_elaphus Capreolus_capreolus; do

    source="$INPUT/$species"
    destination="$OUTPUT/$species"

    if [[ ! -d "$source" ]]; then
        echo "ERROR: Missing input directory: $source"
        exit 1
    fi

    mkdir -p "$destination/fastqc"
    mkdir -p "$destination/multiqc_v1.35"

    mapfile -d '' -t files < <(
        find "$source" -type f \
            -name '*_R[12].trimmed.fastq.gz' \
            -print0 | sort -z
    )

    if [[ "${#files[@]}" -ne 40 ]]; then
        echo "ERROR: Expected 40 trimmed FASTQ files for $species."
        echo "Found: ${#files[@]}"
        exit 1
    fi

    if [[ -e "$destination/multiqc_v1.35/multiqc_report.html" ]]; then
        echo "ERROR: Existing MultiQC report for $species."
        echo "Refusing to overwrite the previous QC results."
        exit 1
    fi

    echo
    echo "===== $species ====="
    echo "FASTQ files: ${#files[@]}"
    echo "Running FastQC..."

    "$FASTQC" \
        --threads 2 \
        --noextract \
        --outdir "$destination/fastqc" \
        "${files[@]}" \
        > "$destination/fastqc.log" 2>&1

    zip_count=$(
        find "$destination/fastqc" -maxdepth 1 \
            -name '*_fastqc.zip' -type f | wc -l
    )

    if [[ "$zip_count" -ne 40 ]]; then
        echo "ERROR: Expected 40 FastQC reports, found $zip_count"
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
echo "SUCCESS: Post-Cutadapt QC completed for both deer species."
