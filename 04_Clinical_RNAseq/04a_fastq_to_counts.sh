#!/usr/bin/env bash
# OPTIONAL template: use only if the recorded sequencing workflow matches.
# Input samples.tsv: sample<TAB>R1<TAB>R2 (header required, absolute paths recommended).
# Set reference index prefix and GENCODE GTF from the actual annotation release.
set -euo pipefail
: "${SAMPLE_SHEET:?Set SAMPLE_SHEET}"
: "${HISAT2_INDEX:?Set HISAT2_INDEX}"
: "${GENCODE_GTF:?Set GENCODE_GTF}"
: "${STRAND:?Set STRAND=0/1/2 after verifying library strandedness}"
THREADS=${THREADS:-8}
OUT=${OUT:-results/04a_fastq}
mkdir -p "$OUT"/{qc,filtered,bam}
bams=()
while IFS=$'\t' read -r sample r1 r2; do
  [[ "$sample" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "Unsafe sample ID"; exit 1; }
  test -s "$r1" && test -s "$r2"
  fastqc -t "$THREADS" -o "$OUT/qc" "$r1" "$r2"
  fastp -i "$r1" -I "$r2" -o "$OUT/filtered/${sample}_R1.fq.gz" -O "$OUT/filtered/${sample}_R2.fq.gz" \
    --thread "$THREADS" --json "$OUT/qc/${sample}.json" --html "$OUT/qc/${sample}.html"
  hisat2 -x "$HISAT2_INDEX" -1 "$OUT/filtered/${sample}_R1.fq.gz" -2 "$OUT/filtered/${sample}_R2.fq.gz" -p "$THREADS" \
    2>"$OUT/qc/${sample}_hisat2.log" | samtools sort -@ "$THREADS" -o "$OUT/bam/${sample}.bam"
  bams+=("$OUT/bam/${sample}.bam")
done < <(tail -n +2 "$SAMPLE_SHEET")
(( ${#bams[@]} > 0 ))
# Confirm paired-end fragment counting and other options from original records.
featureCounts -T "$THREADS" -p --countReadPairs -s "$STRAND" -t exon -g gene_id \
  -a "$GENCODE_GTF" -o "$OUT/featureCounts.tsv" "${bams[@]}"
# Convert gene IDs to approved symbols using the actual GTF mapping before 04_clinical_bulk.R.
