#!/usr/bin/env bash
# Parallel byte-range download of one large file, with per-part resume; verifies total size.
# usage: fetch_ranged.sh <url> <out_file> [parts=8]
set -euo pipefail
url=$1; out=$2; n=${3:-8}
size=$(curl -sIL "$url" | grep -i '^content-length' | tail -1 | tr -dc 0-9)
[ -n "$size" ] || { echo "no content-length"; exit 1; }
chunk=$(( (size + n - 1) / n ))
for i in $(seq 0 $((n - 1))); do
  s=$(( i * chunk )); e=$(( s + chunk - 1 )); [ $e -ge $size ] && e=$(( size - 1 ))
  part="$out.part$i"; have=$( [ -f "$part" ] && stat -c %s "$part" || echo 0 )
  want=$(( e - s + 1 ))
  if [ "$have" -lt "$want" ]; then
    ( curl -sfL --retry 8 -r $(( s + have ))-$e "$url" >> "$part" ) &
  fi
done
wait
cat $(for i in $(seq 0 $((n - 1))); do echo "$out.part$i"; done) > "$out"
got=$(stat -c %s "$out"); [ "$got" -eq "$size" ] || { echo "size mismatch $got != $size"; exit 1; }
rm -f "$out".part*; echo "ok $out $size bytes"
