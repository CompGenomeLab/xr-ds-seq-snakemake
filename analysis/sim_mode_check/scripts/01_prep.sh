#!/usr/bin/env bash
# Build shared mappability mask, masked ron, masked input pool, and per-sample masked templates.
set -euo pipefail
ROOT=${ROOT:-/cta/users/cazgari/pipelines/xr-ds-seq-snakemake}
A=$ROOT/analysis/sim_mode_check
W=$A/work
ENV=$A/env/bin
PRE=${PRE:-$ROOT/.snakemake/conda/777adcea0271c13f3e2fa47a7d7d5c54_/bin}  # pipeline simulation env (boquila 0.6.1, bowtie2 2.5.4, samtools 1.22.1)
GENOME=$ROOT/resources/ref_genomes/hg38/genome_hg38.fa
INPUT_BED=$ROOT/results/input/SRR11147234/SRR11147234_hg38_pe.bed
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"
mkdir -p $W
cd $W

# chrom list / sizes
printf "%s\n" $CHROMS > chroms.txt
awk 'NR==FNR{k[$1]=1;next} ($1 in k){print $1"\t"$2}' chroms.txt $GENOME.fai > chrom.sizes

# 1) mask: Umap k24 uniquely-mappable regions on chr1-22,X, length >= 47
if [[ ! -s mask.bed ]]; then
  zcat $A/downloads/k24.umap.bed.gz | awk 'NR==FNR{k[$1]=1;next} ($1 in k) && ($3-$2>=47){print $1"\t"$2"\t"$3}' chroms.txt - \
    | sort -k1,1 -k2,2n -S 8G > mask.bed
fi
echo "mask regions: $(wc -l < mask.bed)  bp: $(awk '{s+=$3-$2}END{print s}' mask.bed)"

# 2) masked ron
if [[ ! -s mask.ron ]]; then
  # boquila 0.6.1 samples start in [start+len, end-len): pad start by modal read length (26) to undo left-edge skip
  awk 'BEGIN{print "["} {s=$2-26; if(s<0)s=0; printf "(name: \"%s\", start: %d, end: %d),\n",$1,s,$3} END{print "]"}' mask.bed > mask.ron
fi

# 3) masked input pool: input fragments clipped to mask pieces >= 47 bp, strand kept
if [[ ! -s input_masked.bed ]]; then
  awk 'NR==FNR{k[$1]=1;next} ($1 in k)' chroms.txt $INPUT_BED \
    | $ENV/bedtools intersect -a stdin -b mask.bed \
    | awk 'BEGIN{OFS="\t"} $3-$2>=47{print $1,$2,$3,$1":"$2"-"$3,0,$6}' > input_masked.bed && touch .pool47
  echo "input pieces: $(wc -l < input_masked.bed)  bp: $(awk '{s+=$3-$2}END{print s}' input_masked.bed)"
fi
if [[ ! -e .pool47 ]]; then  # pool built with an older, shorter threshold: re-filter
  awk '$3-$2>=47' input_masked.bed > input_masked.tmp && mv input_masked.tmp input_masked.bed && touch .pool47
fi
if [[ ! -s input_masked.fa ]]; then
  $ENV/python $A/scripts/bed2fa.py $GENOME chroms.txt input_masked.bed input_masked.fa
fi

# 4) per-sample templates: real reads on chr1-22,X fully inside mask
for s in HeLa_CPD_1h_XR HeLa_64PP_30min_XR; do
  if [[ ! -s ${s}_real_masked.bed ]]; then
    awk 'NR==FNR{k[$1]=1;next} ($1 in k)' chroms.txt $ROOT/results/XR/$s/${s}_hg38_sorted_chr.bed \
      | $ENV/bedtools intersect -a stdin -b mask.bed -f 1.0 -u > ${s}_real_masked.bed
    $ENV/python $A/scripts/bed2fa.py $GENOME chroms.txt ${s}_real_masked.bed ${s}_template.fa
  fi
  echo "$s real total: $(wc -l < $ROOT/results/XR/$s/${s}_hg38_sorted_chr.bed)  masked: $(wc -l < ${s}_real_masked.bed)"
done
echo done
