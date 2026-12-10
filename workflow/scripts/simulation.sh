#!/usr/bin/env bash
# Simulates reads with the same sequence content as a sample's reads, either
# from the genome or from a simulation input's reads.
#
# Usage: simulation.sh <in.bed> <genome.fa> <regions.ron|input.fasta> \
#                      <bowtie2 index prefix> <out.bed> <out.fa> <log>
#
#   regions.ron   simulate from the genome, in the regions of this index
#   input.fasta   simulate from these input reads, then map the simulated
#                 reads back to the genome with bowtie2
#
# Intermediate files are removed when the script exits, whether it succeeds
# or fails.

set -euo pipefail

bed=$1
genome=$2
source=$3
index=$4
out_bed=$5
out_fa=$6
log=$7

exec > "$log" 2>&1

trap 'rm -f "$bed.fa" "$out_fa.sam" "$out_fa.bam" "${out_fa}_sorted.bam" "${out_fa}_sorted.bam.bai"' EXIT

bedtools getfasta \
-fi "$genome" \
-bed "$bed" \
-fo "$bed.fa" \
-s

if [[ "$source" == *.ron ]]; then

    boquila \
    --fasta "$bed.fa" \
    --bed "$out_bed" \
    --ref "$genome" \
    --seed 1 \
    --kmer 2 \
    --regions "$source" \
    > "$out_fa"

else

    boquila \
    --fasta "$bed.fa" \
    --inseqFasta \
    --inseq "$source" \
    --seed 1 \
    --kmer 2 \
    > "$out_fa"

    bowtie2 \
    -p 16 \
    --seed 1 \
    --reorder \
    -x "$index" \
    -f "$out_fa" -S "$out_fa.sam"

    samtools view -Sbh -o "$out_fa.bam" "$out_fa.sam"

    samtools sort "$out_fa.bam" > "${out_fa}_sorted.bam"

    samtools index "${out_fa}_sorted.bam" "${out_fa}_sorted.bam.bai"

    samtools view -b "${out_fa}_sorted.bam" |
    bedtools bamtobed > "$out_bed"

fi
