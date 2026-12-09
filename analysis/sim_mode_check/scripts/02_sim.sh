#!/usr/bin/env bash
# Usage: 02_sim.sh <sample> <ron|input>
# Masked simulation. Template = masked real reads. Same seed/kmer as pipeline.
set -euo pipefail
S=$1; MODE=$2
ROOT=${ROOT:-/cta/users/cazgari/pipelines/xr-ds-seq-snakemake}
W=$ROOT/analysis/sim_mode_check/work
PRE=${PRE:-$ROOT/.snakemake/conda/777adcea0271c13f3e2fa47a7d7d5c54_/bin}  # pipeline simulation env (boquila 0.6.1, bowtie2 2.5.4, samtools 1.22.1)
export PATH=$PRE:$PATH
GENOME=$ROOT/resources/ref_genomes/hg38/genome_hg38.fa
IDX=$ROOT/resources/ref_genomes/hg38/Bowtie2/genome_hg38
cd $W

if [[ $MODE == ron ]]; then
  boquila --fasta ${S}_template.fa --bed ${S}_sim_ronmask.unsorted.bed --ref $GENOME \
    --seed 1 --kmer 2 --regions mask.ron > ${S}_sim_ronmask.fa
  sort -k1,1 -k2,2n -S 8G ${S}_sim_ronmask.unsorted.bed > ${S}_sim_ronmask.bed
  rm ${S}_sim_ronmask.unsorted.bed
else
  boquila --fasta ${S}_template.fa --inseqFasta --inseq input_masked.fa \
    --seed 1 --kmer 2 > ${S}_sim_inputmask.fa
  # realign for coordinates; keep ALL reads (no MAPQ filter), MAPQ kept in col5 for diagnostics
  bowtie2 -p ${SLURM_CPUS_PER_TASK:-16} --seed 1 --reorder -x $IDX -f ${S}_sim_inputmask.fa 2> ${S}_sim_inputmask.bt2.log \
    | samtools view -b -F 4 - | bedtools bamtobed -i stdin \
    | sort -k1,1 -k2,2n -S 8G > ${S}_sim_inputmask.bed
fi
echo "$S $MODE reads: $(wc -l < ${S}_sim_${MODE}mask.bed)"
