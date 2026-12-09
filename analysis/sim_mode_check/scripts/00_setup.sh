#!/usr/bin/env bash
# Create the analysis env and fetch the covariate tracks, checking them against the
# checksums of the files used in the original run.
set -euo pipefail
ROOT=${ROOT:-/cta/users/cazgari/pipelines/xr-ds-seq-snakemake}
A=$ROOT/analysis/sim_mode_check
cd $A
mkdir -p logs downloads

if [[ ! -x env/bin/python ]]; then
  conda create -y -q -p ./env -c conda-forge -c bioconda \
    python=3.11 pandas=3.1.2 numpy=2.4.6 scipy=1.17.1 statsmodels=0.15.0 matplotlib=3.11.2 \
    bedtools=2.31.1 ucsc-liftover=502 ucsc-bigwigtobedgraph=502 > logs/env.log 2>&1
fi

cd downloads
for u in \
  https://bismap.hoffmanlab.org/raw/hg38/k24.umap.bed.gz \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeHaibGenotype/wgEncodeHaibGenotypeHelas3RegionsRep2.bedLogR.gz \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeUwRepliSeq/wgEncodeUwRepliSeqHelas3WaveSignalRep1.bigWig \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz; do
  [[ -s $(basename $u) ]] || wget -q $u
done
md5sum -c - <<'EOF'
d9836ba818d4aca29c83c69b6b22a5d0  k24.umap.bed.gz
ab32df8dbb81b571593fed3b92ff57c5  wgEncodeHaibGenotypeHelas3RegionsRep2.bedLogR.gz
7038a008e9e4070f768308f1780dd9e2  wgEncodeUwRepliSeqHelas3WaveSignalRep1.bigWig
35887f73fe5e2231656504d1f6430900  hg19ToHg38.over.chain.gz
EOF
