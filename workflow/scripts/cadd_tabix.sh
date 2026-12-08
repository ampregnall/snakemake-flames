#!/usr/bin/env bash
# Drop-in replacement for `tabix` used by FLAMES's local CADD lookup.
#
# FLAMES runs `{tabix} {CADD_file} {chr}:{pos}-{pos}` once per variant and accepts a
# single CADD file. The pipeline passes this script as the "tabix" binary and all CADD
# files (e.g. SNVs + indels) as the "CADD file", so FLAMES effectively runs:
#     cadd_tabix.sh SNV.tsv.gz INDEL.tsv.gz 1:12345-12345
# Each file is queried and the hits concatenated (all CADD files share the
# Chrom/Pos/Ref/Alt/RawScore/PHRED layout; FLAMES then matches on the alleles).
#
# FLAMES encodes chrX as 23 while CADD files use X, so 23 is translated here.
# The tabix binary can be overridden with CADD_TABIX.
set -uo pipefail   # no -e: a file lacking a contig must not abort the other lookups

if (( $# < 2 )); then
  echo "usage: $0 CADD_FILE [CADD_FILE ...] REGION" >&2
  exit 2
fi

region="${!#}"
files=("${@:1:$#-1}")

case "$region" in
  23:*) region="X:${region#23:}" ;;
  24:*) region="Y:${region#24:}" ;;
esac

for f in "${files[@]}"; do
  "${CADD_TABIX:-tabix}" "$f" "$region"
done
