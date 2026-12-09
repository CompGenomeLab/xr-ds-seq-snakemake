#!/usr/bin/env bash
#
# Builds the integration test data in .tests/integration/data/ from public
# NHF1 libraries (the samples used as examples in the README). Only needed to
# rebuild the data; the result is committed.
#
#   reference  chr21:30,000,001-35,000,000 of hg38, renamed "chr21" and
#              shifted to start at 1, with the matching part of the
#              Umap k50 mappability track
#   XR (SE)    NHF1 CPD 1h XR-seq rep1, SRR3062593
#   DS (PE)    NHF1 CPD 1h Damage-seq rep1, SRR5461433
#   input (PE) NHF1 input, SRR5461463
#
# The first reads of each run are trimmed and aligned to the whole hg38
# genome the way the workflow does it. A read is taken only if it aligned
# inside the slice with MAPQ >= 20, so reads from elsewhere in the genome that
# resemble the slice are left out. The selected reads are written out as they
# were sequenced, adapters included, because the workflow starts from raw
# reads.
#
# Usage, from the repository root, with the tools of make_data.yaml on PATH
# and internet access for the downloads:
#
#   bash .tests/integration/make_data.sh THREADS
#
# Expects the hg38 genome, its Bowtie2 index and mappability BED at the paths
# below.

set -euo pipefail

THREADS=${1:-8}

CHROM=chr21
START=30000001      # 1-based, inclusive
END=35000000
MARGIN=300          # reads must lie this far inside the slice
OFFSET=$((START - 1))

N_XR=10000
N_DS=5000
N_INPUT=5000
SPOTS=10000000      # reads (or pairs) of each run aligned to find slice reads

XR_RUN=SRR3062593
DS_RUN=SRR5461433
INPUT_RUN=SRR5461463

# Adapters and filters of config/config_initial.yaml.
XR_ADAPTER=TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG
DS_ADAPTER=GACTGGTTCCAATTGAAAGTGCTCTTCCGATCT

GENOME=resources/ref_genomes/hg38/genome_hg38.fa
INDEX=resources/ref_genomes/hg38/Bowtie2/genome_hg38
MAPPABILITY=resources/ref_genomes/hg38/mappability_hg38.bed

OUT=.tests/integration/data
TMP=$(mktemp -d "${TMPDIR:-/tmp}/xrds_test_data.XXXXXX")
trap 'rm -rf "$TMP"' EXIT
mkdir -p "$OUT"

log() { echo "$(date '+%H:%M:%S') $*" >&2; }

# Names of the reads in a SAM stream that start and end inside the slice.
names_in_slice() {
    awk -v c="$CHROM" -v s=$((START + MARGIN)) -v e=$((END - MARGIN)) \
        '$3 == c && $4 >= s && $4 <= e { print $1 }'
}

# n names, after a shuffle that is the same on every run.
pick() {
    sort -u | shuf -n "$1" --random-source=<(yes 1)
}

# Raw records of the given names; descriptions are dropped from the headers.
pull() {
    seqkit grep -j "$THREADS" -f "$1" "$2" | seqkit replace -p '\s.*$' -r ''
}

# First $SPOTS reads of a run, one file per mate.
download() {
    fastq-dump --split-files --gzip -X "$SPOTS" -O "$TMP" "$1"
}

log "Reference slice"
samtools faidx "$GENOME" "$CHROM:$START-$END" \
    | sed "1s/.*/>$CHROM/" | gzip -n > "$OUT/genome.fa.gz"

awk -v c="$CHROM" -v s=$OFFSET -v e=$END 'BEGIN { OFS = "\t" }
    $1 == c && $3 > s && $2 < e {
        a = ($2 < s ? s : $2) - s; b = ($3 > e ? e : $3) - s
        $2 = a; $3 = b; print
    }' "$MAPPABILITY" | gzip -n > "$OUT/mappability.bed.gz"

log "Downloading the first $SPOTS reads of $XR_RUN, $DS_RUN and $INPUT_RUN"
download "$XR_RUN" &
download "$DS_RUN" &
download "$INPUT_RUN" &
wait

log "XR reads"
cutadapt -j "$THREADS" -a "$XR_ADAPTER" --discard-untrimmed -m 13 -M 35 \
    -o "$TMP/xr_trim.fastq.gz" "$TMP/${XR_RUN}_1.fastq.gz" > "$TMP/xr_cutadapt.log"
bowtie2 -p "$THREADS" --seed 1 --reorder -x "$INDEX" \
    -U "$TMP/xr_trim.fastq.gz" 2> "$TMP/xr_bowtie2.log" \
    | samtools view -q 20 -F 0x904 - \
    | names_in_slice | pick "$N_XR" > "$TMP/xr.names"
pull "$TMP/xr.names" "$TMP/${XR_RUN}_1.fastq.gz" | gzip -n > "$OUT/xr.fastq.gz"

log "DS reads"
cutadapt -j "$THREADS" -g "$DS_ADAPTER" -G "$DS_ADAPTER" --discard-trimmed \
    -o "$TMP/ds_trim_1.fastq.gz" -p "$TMP/ds_trim_2.fastq.gz" \
    "$TMP/${DS_RUN}_1.fastq.gz" "$TMP/${DS_RUN}_2.fastq.gz" > "$TMP/ds_cutadapt.log"
bowtie2 -p "$THREADS" -X 1000 --seed 1 --reorder -x "$INDEX" \
    -1 "$TMP/ds_trim_1.fastq.gz" -2 "$TMP/ds_trim_2.fastq.gz" 2> "$TMP/ds_bowtie2.log" \
    | samtools view -q 20 -f 0x42 -F 0x904 - \
    | names_in_slice | pick "$N_DS" > "$TMP/ds.names"
pull "$TMP/ds.names" "$TMP/${DS_RUN}_1.fastq.gz" | gzip -n > "$OUT/ds_1.fastq.gz"
pull "$TMP/ds.names" "$TMP/${DS_RUN}_2.fastq.gz" | gzip -n > "$OUT/ds_2.fastq.gz"

log "Input reads"
bowtie2 -p "$THREADS" -X 1000 --seed 1 --reorder -x "$INDEX" \
    -1 "$TMP/${INPUT_RUN}_1.fastq.gz" -2 "$TMP/${INPUT_RUN}_2.fastq.gz" \
    2> "$TMP/input_bowtie2.log" \
    | samtools view -q 20 -f 0x42 -F 0x904 - \
    | names_in_slice | pick "$N_INPUT" > "$TMP/input.names"
pull "$TMP/input.names" "$TMP/${INPUT_RUN}_1.fastq.gz" | gzip -n > "$OUT/input_1.fastq.gz"
pull "$TMP/input.names" "$TMP/${INPUT_RUN}_2.fastq.gz" | gzip -n > "$OUT/input_2.fastq.gz"

log "Done"
for f in "$TMP"/*_cutadapt.log; do
    echo "$(basename "$f"):"; grep -E "processed|written" "$f"
done
for f in "$TMP"/*_bowtie2.log; do
    echo "$(basename "$f"): $(tail -1 "$f")"
done
for f in "$OUT"/*.fastq.gz; do
    echo "$(basename "$f") $(( $(zcat "$f" | wc -l) / 4 )) reads," \
        "length $(zcat "$f" | awk 'NR % 4 == 2 { print length($0) }' | sort -n | uniq -c | sort -rn | head -1 | awk '{ print $2 }')"
done
ls -l "$OUT"
