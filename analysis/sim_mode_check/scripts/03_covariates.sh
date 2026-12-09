#!/usr/bin/env bash
# Per-bin covariates (hg38, chr1-22,X): mappable bp, GC, CN logR (ENCODE HAIB HeLa-S3 array), RT (ENCODE UW HeLa-S3 wave).
set -euo pipefail
A=/cta/users/cazgari/pipelines/xr-ds-seq-snakemake/analysis/sim_mode_check
W=$A/work; D=$A/downloads; E=$A/env/bin
GENOME=/cta/users/cazgari/pipelines/xr-ds-seq-snakemake/resources/ref_genomes/hg38/genome_hg38.fa
cd $W

# hg19 tracks -> 10 kb pieces -> liftOver -> hg38
zcat $D/wgEncodeHaibGenotypeHelas3RegionsRep2.bedLogR.gz \
  | awk 'BEGIN{OFS="\t"}{for(s=$2;s<$3;s+=10000){e=s+10000; if(e>$3)e=$3; print $1,s,e,$10}}' > cn_hg19_10k.bed
$E/liftOver -bedPlus=3 cn_hg19_10k.bed $D/hg19ToHg38.over.chain.gz cn_hg38_10k.bed cn_unmapped.bed

$E/bigWigToBedGraph $D/wgEncodeUwRepliSeqHelas3WaveSignalRep1.bigWig rt_hg19.bg
$E/liftOver -bedPlus=3 rt_hg19.bg $D/hg19ToHg38.over.chain.gz rt_hg38.bg rt_unmapped.bed

for B in 1000000 100000; do
  $E/bedtools makewindows -g chrom.sizes -w $B | sort -k1,1 -k2,2n > bins_$B.bed
  # mappable bp
  $E/bedtools coverage -a bins_$B.bed -b mask.bed | cut -f1-3,5 > map_$B.tsv
  # GC fraction (of non-N bases) + N fraction
  $E/bedtools nuc -fi $GENOME -bed bins_$B.bed | awk 'BEGIN{OFS="\t"} NR>1{acgt=$6+$7+$8+$9; gc=(acgt>0)?($7+$8)/acgt:"NA"; print $1,$2,$3,gc,$10/$12}' > gc_$B.tsv
  # CN logR: bp-weighted mean
  sort -k1,1 -k2,2n cn_hg38_10k.bed | $E/bedtools map -a bins_$B.bed -b - -c 4 -o mean > cn_$B.tsv
  # RT: mean
  sort -k1,1 -k2,2n rt_hg38.bg | $E/bedtools map -a bins_$B.bed -b - -c 4 -o mean > rt_$B.tsv
done
echo done
