#!/usr/bin/env bash
# Submit steps 01-07 as a SLURM dependency chain, with the resources of the original run.
# Run after 00_setup.sh, from analysis/sim_mode_check/. Set SBATCH_ARGS for another cluster.
set -euo pipefail
S="sbatch --parsable ${SBATCH_ARGS:--A adelab -p genomics --qos adelab}"
cd "$(dirname "$0")/.."
mkdir -p logs

P=$($S -J simchk_prep -c 4 --mem 48G -t 24:00:00 -o logs/01_prep.%j.log scripts/01_prep.sh)
C=$($S -J simchk_cov -c 2 --mem 16G -t 6:00:00 -d afterok:$P -o logs/03_cov.%j.log scripts/03_covariates.sh)
J=""
for s in HeLa_CPD_1h_XR HeLa_64PP_30min_XR; do
  for m in ron input; do
    j=$($S -J simchk_${m}_$s -c 16 --mem 96G -t 24:00:00 -d afterok:$P \
          -o logs/02_sim_${s}_${m}.%j.log scripts/02_sim.sh $s $m)
    J="$J:$j"
  done
done
K=$($S -J simchk_count -c 1 --mem 16G -t 6:00:00 -d afterok$J -o logs/04_count.%j.log scripts/04_count.sh)
$S -J simchk_analyze -c 2 --mem 32G -t 4:00:00 -d afterok:$K:$C -o logs/05_analyze.%j.log \
   --wrap "env/bin/python scripts/05_analyze.py"
$S -J simchk_tsnts -c 2 --mem 32G -t 6:00:00 -d afterok$J -o logs/06_tsnts.%j.log scripts/06_tsnts.sh
$S -J simchk_comp -c 1 --mem 8G -t 2:00:00 -d afterok$J -o logs/07_comp.%j.log \
   --wrap "env/bin/python scripts/07_composition.py"
