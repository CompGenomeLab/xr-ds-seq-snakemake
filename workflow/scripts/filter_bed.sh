#!/usr/bin/env bash
# Filters a BED file the same way for sample, input and simulated reads.
#
# Usage: filter_bed.sh <in.bed> <out.bed> <regex> [mappability.bed]
#
#   regex            extended regex (grep -E) a line must match to be kept
#   mappability.bed  optional; when given, only intervals lying fully inside
#                    one of its regions are kept (bedtools intersect -u -f 1.0)

set -euo pipefail

in=$1
out=$2
regex=$3
mappability=${4:-}

if [[ -n "$mappability" ]]; then
    grep -E "$regex" "$in" |
    bedtools intersect -a stdin -b "$mappability" -u -f 1.0 > "$out"
else
    grep -E "$regex" "$in" > "$out"
fi
