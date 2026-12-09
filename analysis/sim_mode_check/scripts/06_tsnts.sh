#!/usr/bin/env bash
# Sanity: TS/NTS on protein-coding genes per track. TS = read strand opposite to gene strand (XR-seq convention).
set -euo pipefail
ROOT=${ROOT:-/cta/users/cazgari/pipelines/xr-ds-seq-snakemake}
A=$ROOT/analysis/sim_mode_check; W=$A/work; E=$A/env/bin
GTF=${GTF:-/cta/users/cazgari/pipelines/g4/resources/ref_genomes/hg38_rnaseq_v35/gencode.v35.annotation.gtf}
cd $W
awk 'BEGIN{OFS="\t"} NR==FNR{k[$1]=1;next} ($1 in k) && $3=="gene" && /gene_type "protein_coding"/ && ($5-$4>=25000) && ($5-$4<=300000){
  match($0,/gene_name "[^"]+"/); g=substr($0,RSTART+11,RLENGTH-12); print $1,$4-1,$5,g,0,$7}' chroms.txt $GTF \
  | sort -k1,1 -k2,2n > genes_pc.bed
echo "genes: $(wc -l < genes_pc.bed)"
mkdir -p $A/report
out=$A/report/tsnts.tsv
echo -e "sample\ttrack\tTS\tNTS\tTS_over_NTS" > $out
for s in HeLa_CPD_1h_XR HeLa_64PP_30min_XR; do
  R=$ROOT/results/XR/$s
  for t in real:$R/${s}_hg38_sorted_chr.bed real_masked:${s}_real_masked.bed sim_input:$R/${s}_hg38_XR_sim.bed \
           sim_ron:$R/${s}_hg38_XR_sim_noinput.bed sim_ronmask:${s}_sim_ronmask.bed sim_inputmask:${s}_sim_inputmask.bed; do
    lab=${t%%:*}; f=${t#*:}
    ts=$($E/bedtools intersect -a genes_pc.bed -b $f -S -c | awk '{s+=$7}END{print s}')
    nts=$($E/bedtools intersect -a genes_pc.bed -b $f -s -c | awk '{s+=$7}END{print s}')
    echo -e "$s\t$lab\t$ts\t$nts\t$(awk -v a=$ts -v b=$nts 'BEGIN{printf "%.4f", a/b}')" >> $out
  done
done
cat $out
