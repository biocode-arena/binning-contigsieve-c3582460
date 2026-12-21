#!/usr/bin/env bash
# ContigSieve entry point:
#   run.sh <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>
set -euo pipefail
if [ "$#" -ne 5 ]; then
  echo "usage: run.sh <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>" >&2
  exit 2
fi
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$HERE/build/contigsieve"
if [ ! -x "$BIN" ]; then
  bash "$HERE/build.sh" >&2
fi
THREADS="$5"
case "$THREADS" in ''|*[!0-9]*) THREADS=1 ;; esac
[ "$THREADS" -ge 1 ] || THREADS=1
mkdir -p "$(dirname "$4")" 2>/dev/null || true
exec "$BIN" --fasta "$1" --depth "$2" --bams "$3" --out "$4" --threads "$THREADS"
