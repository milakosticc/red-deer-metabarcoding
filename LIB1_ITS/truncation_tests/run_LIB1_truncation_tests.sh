#!/bin/bash

set -euo pipefail

BASE="/home/mila/aapraksa/samples/working/Plants_ITS"

cd "$BASE"

mkdir -p truncation_tests
mkdir -p logs/truncation_tests

DB="taxonomy/reference/Slovenia_ITS2/Slovenia_BOLD_NCBI_Plantae_ITS2_SINTAX.fasta"

BASELINE_TAX="taxonomy/otu_97/slovenia_bold_ncbi/LIB1_OTU97_Slovenia_BOLD_NCBI_sintax_0.8.tsv"

SUMMARY="truncation_tests/LIB1_truncation_comparison.tsv"


# Count baseline accepted unique genera dynamically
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


printf "Truncation\tFiltered_reads\tMerged_reads\tNonchim_reads\tASVs\tOTUs97\tUnique_genera\n" > "$SUMMARY"

# Existing no-truncation baseline
printf "0\t777196\t586043\t473936\t720\t162\t%s\n" \
  "$BASELINE_GENERA" >> "$SUMMARY"


for T in 180 200 220
do

    echo
    echo "======================================"
    echo "RUNNING LIB1 truncLen = ${T}/${T}"
    echo "======================================"

    Rscript scripts/LIB1_truncation_test.R "$T" \
      2>&1 | tee "logs/truncation_tests/T${T}_DADA2.log"

    TESTDIR="truncation_tests/T${T}"


    # OTU97 CLUSTERING
    vsearch \
      --cluster_size "${TESTDIR}/ASVs_with_size.fasta" \
      --id 0.97 \
      --sizein \
      --sizeout \
      --centroids "${TESTDIR}/OTU97_centroids.fasta" \
      --uc "${TESTDIR}/OTU97_clusters.uc" \
      --threads 8 \
      --log "${TESTDIR}/OTU97_cluster.log"


    # TAXONOMY WITH FINAL SLOVENIA BOLD+NCBI DATABASE
    vsearch \
      --sintax "${TESTDIR}/OTU97_centroids.fasta" \
      --db "$DB" \
      --tabbedout "${TESTDIR}/OTU97_Slovenia_BOLD_NCBI_sintax_0.8.tsv" \
      --sintax_cutoff 0.8 \
      --strand both \
      --threads 8 \
      --log "${TESTDIR}/OTU97_SINTAX.log"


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
      }' "${TESTDIR}/OTU97_Slovenia_BOLD_NCBI_sintax_0.8.tsv" \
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
echo "LIB1 TRUNCATION TEST COMPLETE"
echo "======================================"

column -t -s $'\t' "$SUMMARY"
