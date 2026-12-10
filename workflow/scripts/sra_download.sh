#!/usr/bin/env bash
# Downloads one or more SRA runs and writes them as one gzipped fastq per mate.
#
# Usage: sra_download.sh <single|paired> <srr[:srr...]> <tmpdir> <threads> \
#                        <out.fastq.gz> [out_2.fastq.gz]
#
#   srr      run accessions joined with ":"; their reads are concatenated in
#            the given order
#   tmpdir   scratch directory for this job only; it is emptied first and
#            removed when the script exits, whether it succeeds or fails
#   threads  used by fasterq-dump and pigz
#
# Each run is prefetched, validated, dumped with fasterq-dump and compressed
# with pigz straight into the output (concatenated gzip members are valid
# gzip), and its .sra and fastq files are removed before the next run starts.
# On failure the outputs are removed too, so a partial file never looks done.
# fasterq-dump --concatenate-reads (single) and --split-files (paired) give
# the same reads as fastq-dump without options and with --split-files.

set -euo pipefail

layout=$1
srrs=$2
tmp=$3
threads=$4
out1=$5
out2=${6:-}

log() { echo "$(date -R): $*"; }

outputs=("$out1")
[[ "$layout" == "paired" ]] && outputs+=("$out2")

case "$layout" in
    single) [[ -z "$out2" ]] || { log "single layout takes one output"; exit 1; } ;;
    paired) [[ -n "$out2" ]] || { log "paired layout needs two outputs"; exit 1; } ;;
    *) log "unknown layout '$layout'"; exit 1 ;;
esac

IFS=":" read -ra runs <<< "$srrs"
if [[ ${#runs[@]} -eq 0 ]]; then
    log "No SRR id given"
    exit 1
fi

on_exit() {
    status=$?
    rm -rf "$tmp"
    rmdir "$(dirname "$tmp")" 2> /dev/null || true
    if [[ $status -ne 0 ]]; then
        rm -f "${outputs[@]}"
        log "Process failed"
    fi
    exit $status
}
trap on_exit EXIT

rm -rf "$tmp" "${outputs[@]}"
mkdir -p "$tmp"

# Two mates are compressed at once, each with half of the threads.
if [[ "$layout" == "paired" ]]; then
    zthreads=$(( threads > 1 ? threads / 2 : 1 ))
else
    zthreads=$threads
fi

log "$layout-end layout, runs: ${runs[*]}"

for srr in "${runs[@]}"; do
    log "Downloading $srr"
    prefetch "$srr" --max-size u -O "$tmp"
    vdb-validate "$tmp/$srr"

    log "Extracting $srr"
    if [[ "$layout" == "paired" ]]; then
        fasterq-dump "$tmp/$srr/$srr.sra" --split-files \
            --threads "$threads" -t "$tmp/fasterq" -O "$tmp"
        fastqs=("$tmp/${srr}_1.fastq" "$tmp/${srr}_2.fastq")
    else
        fasterq-dump "$tmp/$srr/$srr.sra" --concatenate-reads \
            --threads "$threads" -t "$tmp/fasterq" -O "$tmp"
        fastqs=("$tmp/$srr.fastq")
    fi
    rm -rf "$tmp/$srr" "$tmp/fasterq"

    for fq in "${fastqs[@]}"; do
        [[ -s "$fq" ]] || { log "$srr gave no reads in $(basename "$fq")"; exit 1; }
    done

    log "Compressing $srr"
    pids=()
    for i in "${!fastqs[@]}"; do
        pigz -p "$zthreads" -c "${fastqs[$i]}" >> "${outputs[$i]}" &
        pids+=($!)
    done
    for pid in "${pids[@]}"; do
        wait "$pid"
    done
    rm -f "${fastqs[@]}"
done

log "Done"
