#!/bin/bash

set -euo pipefail

BASE="/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh"

cd "$BASE"

mkdir -p truncation_tests
mkdir -p logs/truncation_tests

LOCAL_DB="taxonomy/reference/Slovenia_trnL/Slovenia_Obitools_trnL_SINTAX.fasta"

SUMMARY="truncation_tests/LIB2_truncation_comparison.tsv"

printf "Truncation\tFiltered_reads\tMerged_reads\tNonchim_reads\tASVs\tOTUs97\tUnique_genera\n" > "$SUMMARY"

# Existing baseline
printf "0\t207326\t192130\t186136\t341\t130\t31\n" >> "$SUMMARY"


for T in 180 200 220
do

    echo
    echo "======================================"
    echo "RUNNING truncLen = ${T}/${T}"
    echo "======================================"

    Rscript scripts/LIB2_truncation_test.R "$T" \
      2>&1 | tee "logs/truncation_tests/T${T}_DADA2.log"


    TESTDIR="truncation_tests/T${T}"


    # ------------------------------------------------------
    # OTU clustering at 97%
    # ------------------------------------------------------

    vsearch \
      --cluster_size "${TESTDIR}/ASVs_with_size.fasta" \
      --id 0.97 \
      --sizein \
      --sizeout \
      --centroids "${TESTDIR}/OTU97_centroids.fasta" \
      --uc "${TESTDIR}/OTU97_clusters.uc" \
      --threads 8 \
      --log "${TESTDIR}/OTU97_cluster.log"


    # ------------------------------------------------------
    # Taxonomic assignment using same local database
    # ------------------------------------------------------

    vsearch \
      --sintax "${TESTDIR}/OTU97_centroids.fasta" \
      --db "$LOCAL_DB" \
      --tabbedout "${TESTDIR}/OTU97_Slovenia_trnL_sintax_0.8.tsv" \
      --sintax_cutoff 0.8 \
      --strand both \
      --threads 8 \
      --log "${TESTDIR}/OTU97_SINTAX.log"


    # ------------------------------------------------------
    # Extract statistics
    # ------------------------------------------------------

    FILTERED=$(awk -F'\t' 'NR==2 {print $3}' \
      "${TESTDIR}/DADA2_summary.tsv")

    MERGED=$(awk -F'\t' 'NR==2 {print $6}' \
      "${TESTDIR}/DADA2_summary.tsv")

    ASVS=$(awk -F'\t' 'NR==2 {print $8}' \
      "${TESTDIR}/DADA2_summary.tsv")

    NONCHIM=$(awk -F'\t' 'NR==2 {print $9}' \
      "${TESTDIR}/DADA2_summary.tsv")

    OTUS=$(grep -c '^>' \
      "${TESTDIR}/OTU97_centroids.fasta")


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
      }' "${TESTDIR}/OTU97_Slovenia_trnL_sintax_0.8.tsv" \
      | sort -u \
      | wc -l
    )


    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$T" \
      "$FILTERED" \
      "$MERGED" \
      "$NONCHIM" \
      "$ASVS" \
      "$OTUS" \
      "$GENERA" \
      >> "$SUMMARY"

done


echo
echo "======================================"
echo "LIB2 TRUNCATION TEST COMPLETE"
echo "======================================"

column -t -s $'\t' "$SUMMARY"
