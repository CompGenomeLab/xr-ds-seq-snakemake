#!/usr/bin/env bash
# Count read midpoints per bin (1 Mb, 100 kb) for every track. Output: counts/<label>.tsv (chrom bin1M bin100k n)
set -euo pipefail
ROOT=${ROOT:-/cta/users/cazgari/pipelines/xr-ds-seq-snakemake}
W=$ROOT/analysis/sim_mode_check/work
mkdir -p $W/counts; cd $W

count() { # label file
  [[ -s counts/$1.tsv ]] && return 0
  awk 'NR==FNR{k[$1]=1;next} ($1 in k){m=int(($2+$3)/2); c[$1"\t"int(m/100000)]++}
       END{for(x in c) print x"\t"c[x]}' chroms.txt "$2" > counts/$1.tsv
  echo "$1 $(awk '{s+=$3}END{print s}' counts/$1.tsv)"
}

count input_raw $ROOT/results/input/SRR11147234/SRR11147234_hg38_pe.bed
count input_masked input_masked.bed
for s in HeLa_CPD_1h_XR HeLa_64PP_30min_XR; do
  R=$ROOT/results/XR/$s
  count ${s}__real        $R/${s}_hg38_sorted_chr.bed
  count ${s}__real_masked ${s}_real_masked.bed
  count ${s}__sim_input   $R/${s}_hg38_XR_sim.bed
  count ${s}__sim_ron     $R/${s}_hg38_XR_sim_noinput.bed
  count ${s}__sim_ronmask   ${s}_sim_ronmask.bed
  count ${s}__sim_inputmask ${s}_sim_inputmask.bed
  # MAPQ diagnostic for input-mask sim
  awk '{n++; if($5<20) l++} END{printf "%s inputmask MAPQ<20: %d / %d (%.2f%%)\n", FILENAME, l, n, 100*l/n}' ${s}_sim_inputmask.bed
done
