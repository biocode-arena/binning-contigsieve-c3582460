#!/usr/bin/env bash
# Build ContigSieve inside this directory (no network, no external libraries).
# Tries $CXX first, then common compiler names; falls back to dynamic
# libstdc++ if static linking of the C++ runtime is unavailable.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$HERE/src/contigsieve.cpp"
OUT="$HERE/build/contigsieve"
LOG="$HERE/build/build.log"
TMP="$OUT.tmp.$$"
mkdir -p "$HERE/build"
: > "$LOG"
CANDS=()
if [ -n "${CXX:-}" ]; then CANDS+=("$CXX"); fi
CANDS+=(/opt/nbb-agent-env/bin/g++ g++ c++ clang++)
for cxx in "${CANDS[@]}"; do
  command -v "$cxx" >/dev/null 2>&1 || continue
  for flags in "-static-libstdc++ -static-libgcc" ""; do
    echo "== $cxx $flags" >> "$LOG"
    # shellcheck disable=SC2086
    if "$cxx" -O3 -std=c++17 -pthread $flags -o "$TMP" "$SRC" >> "$LOG" 2>&1; then
      mv -f "$TMP" "$OUT"
      echo "built $OUT ($cxx $flags)"
      exit 0
    fi
  done
done
rm -f "$TMP"
cat "$LOG" >&2
echo "build failed: no working C++17 compiler found" >&2
exit 1
