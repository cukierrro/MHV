#!/usr/bin/env bash
# Fetch the miRBench held-out test sets (Zenodo 14501607, CC-BY-4.0).
# See bench/data/README.md for citation and provenance.
set -euo pipefail
cd "$(dirname "$0")"
BASE="https://zenodo.org/api/records/14501607/files"
for f in AGO2_CLASH_Hejret2023_test.tsv.gz \
         AGO2_eCLIP_Klimentova2022_test.tsv.gz \
         AGO2_eCLIP_Manakov2022_leftout.tsv.gz; do
  if [ -f "$f" ]; then echo "have $f"; continue; fi
  echo "fetching $f"
  curl -fSL --retry 3 -o "$f" "$BASE/$f/content"
done
echo "done - $(ls -1 *.tsv.gz | wc -l) files in $(pwd)"
