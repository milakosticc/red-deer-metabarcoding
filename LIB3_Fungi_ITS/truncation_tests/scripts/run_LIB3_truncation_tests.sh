#!/bin/bash

set -euo pipefail

BASE="/home/mila/aapraksa/samples/working/Fungi_ITS"

cd "$BASE"

mkdir -p truncation_tests
mkdir -p logs/truncation_tests

EUK_DB="../Plants_ITS/taxonomy/reference/EUKARYOME/SINTAX_EUK_ITS_v2.1.fasta"

UNITE_DB="taxonomy/reference/UNITE_v10/utax_reference_dataset_19.02.2025.fasta"

BASELINE_TAX="taxonomy/otu_97/LIB3_OTU97_UNITE_sintax_0.8.tsv"

SUMMARY="truncation_tests/LIB3_truncation_comparison.tsv"

# --------------------------------------------------
# Baseline unique genera
# --------------------------------------------------

BASELINE_GENERA=$(
  awk -F'\t' '
  {
      tax=$4
      n=split(tax,a,",")
      for(i=1;i<=n;i++) {
          if(a[i] ~ /^g:/) {
              sub(/^g:/,"",a[i])
              print a[i]
          }
      }
  }' "$BASELINE_TAX" \
  | sort -u \
  | wc -l
)

printf "Truncation\tFiltered_reads\tMerged_reads\tNonchim_reads\tTarget_fungal_reads\tTarget_fungal_ASVs\tOTUs97\tUnique_genera\n" \
> "$SUMMARY"

# Existing baseline
printf "0\t351497\t341282\t325463\t307096\t211\t157\t%s\n" \
"$BASELINE_GENERA" >> "$SUMMARY"


for T in 180 200 220
do

    echo
    echo "======================================"
    echo "RUNNING LIB3 truncLen = ${T}/${T}"
    echo "======================================"

    TESTDIR="truncation_tests/T${T}"

    # DADA2
    Rscript scripts/LIB3_truncation_test.R "$T" \
      2>&1 | tee "logs/truncation_tests/T${T}_DADA2.log"


    # --------------------------------------------------
    # EUKARYOME broad classification
    # --------------------------------------------------

    vsearch \
      --sintax "${TESTDIR}/nonchim_ASVs.fasta" \
      --db "$EUK_DB" \
      --tabbedout "${TESTDIR}/EUKARYOME_sintax_0.8.tsv" \
      --sintax_cutoff 0.8 \
      --strand both \
      --threads 8 \
      --log "${TESTDIR}/EUKARYOME_sintax.log"


    # Target fungi only
    python scripts/LIB3_truncation_target_filter.py \
      "$TESTDIR"


    # --------------------------------------------------
    # OTU97
    # --------------------------------------------------

    vsearch \
      --cluster_size "${TESTDIR}/target_fungi_ASVs_with_size.fasta" \
      --id 0.97 \
      --sizein \
      --sizeout \
      --centroids "${TESTDIR}/OTU97_centroids.fasta" \
      --uc "${TESTDIR}/OTU97_clusters.uc" \
      --threads 8 \
      --log "${TESTDIR}/OTU97_cluster.log"


    # --------------------------------------------------
    # UNITE taxonomy
    # --------------------------------------------------

    vsearch \
      --sintax "${TESTDIR}/OTU97_centroids.fasta" \
      --db "$UNITE_DB" \
      --tabbedout "${TESTDIR}/OTU97_UNITE_sintax_0.8.tsv" \
      --sintax_cutoff 0.8 \
      --strand both \
      --threads 8 \
      --log "${TESTDIR}/OTU97_UNITE.log"


    # --------------------------------------------------
    # Statistics
    # --------------------------------------------------

    FILTERED=$(
      awk -F'\t' 'NR==2 {print $3}' \
      "${TESTDIR}/DADA2_summary.tsv"
    )

    MERGED=$(
      awk -F'\t' 'NR==2 {print $6}' \
      "${TESTDIR}/DADA2_summary.tsv"
    )

    NONCHIM=$(
      awk -F'\t' 'NR==2 {print $9}' \
      "${TESTDIR}/DADA2_summary.tsv"
    )

    TARGET_ASVS=$(
      awk -F'\t' 'NR==2 {print $1}' \
      "${TESTDIR}/target_fungi_summary.tsv"
    )

    TARGET_READS=$(
      awk -F'\t' 'NR==2 {print $2}' \
      "${TESTDIR}/target_fungi_summary.tsv"
    )

    OTUS=$(
      grep -c '^>' "${TESTDIR}/OTU97_centroids.fasta"
    )

    GENERA=$(
      awk -F'\t' '
      {
          tax=$4
          n=split(tax,a,",")
          for(i=1;i<=n;i++) {
              if(a[i] ~ /^g:/) {
                  sub(/^g:/,"",a[i])
                  print a[i]
              }
          }
      }' "${TESTDIR}/OTU97_UNITE_sintax_0.8.tsv" \
      | sort -u \
      | wc -l
    )


    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$T" \
      "$FILTERED" \
      "$MERGED" \
      "$NONCHIM" \
      "$TARGET_READS" \
      "$TARGET_ASVS" \
      "$OTUS" \
      "$GENERA" \
      >> "$SUMMARY"

done


echo
echo "======================================"
echo "LIB3 TRUNCATION TEST COMPLETE"
echo "======================================"

column -t -s $'\t' "$SUMMARY"
