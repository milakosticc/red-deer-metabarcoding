#!/usr/bin/env bash

set -euo pipefail

# MultiQC aggregates existing FastQC reports.
# Original FASTQ files are not processed again.

BASE="$HOME/a/analysis_output"

echo "MultiQC executable: $(command -v multiqc)"
multiqc --version

for species in Cervus_elaphus Capreolus_capreolus; do
    for marker in ITS2 trnL; do

        input_dir="$BASE/$marker/01_raw_qc/$species/fastqc"
        output_dir="$BASE/$marker/01_raw_qc/$species/multiqc_v1.35"

        if [[ "$marker" == "ITS2" ]]; then
            expected=64
        else
            expected=40
        fi

        # Verify that FastQC reports exist.
        found=$(find "$input_dir" -maxdepth 1 -type f \
            -name "*_fastqc.zip" | wc -l)

        echo
        echo "=================================="
        echo "$species / $marker"
        echo "FastQC reports: $found / $expected"
        echo "=================================="

        if [[ "$found" -ne "$expected" ]]; then
            echo "ERROR: Unexpected number of FastQC reports."
            exit 1
        fi

        mkdir -p "$output_dir"

        report="multiqc_${species}_${marker}_v1.35.html"

        # Prevent accidental overwriting.
        if [[ -e "$output_dir/$report" ]]; then
            echo "ERROR: Report already exists: $output_dir/$report"
            exit 1
        fi

        multiqc "$input_dir" \
            --outdir "$output_dir" \
            --filename "$report"

        test -s "$output_dir/$report"

        echo "Completed: $species / $marker"

    done
done

echo
echo "All four MultiQC reports generated successfully."
