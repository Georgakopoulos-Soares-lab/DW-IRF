#!/bin/bash
# Network transfer only. Run on the Vista transfer-capable login host.
set -euo pipefail
cd "${DWIRF_SCRATCH_ROOT:?Set DWIRF_SCRATCH_ROOT}/experiments/phylop_evolutionary_depth_20261115"
mkdir -p inputs
fetch(){
 local name=$1 url=$2 bytes=$3 file dir got
 file="inputs/${url##*/}"; dir=${url%/*}
 if [ ! -s "$file.md5.expected" ]; then
  curl -fsS --max-time 40 "$dir/md5sum.txt" | awk -v f="${url##*/}" '{n=$NF;sub(/^\*/,"",n);sub(/^\.\//,"",n);if(n==f || (f=="cactus241way.phyloP.bw" && n=="hg38." f))print $1}' > "$file.md5.expected"
 fi
 test "$(wc -l < "$file.md5.expected")" -eq 1
 if [ ! -f "$file" ]; then
  curl -fsS --retry 1 --connect-timeout 20 --max-time 7200 --max-filesize "$bytes" -C - -o "$file.part" "$url"
  test "$(stat -c %s "$file.part")" -eq "$bytes"
  mv "$file.part" "$file"
 fi
 got=$(md5sum "$file" | cut -d' ' -f1)
 test "$got" = "$(cat "$file.md5.expected")"
 printf '%s\t%s\t%s\n' "$name" "$bytes" "$got" > "inputs/$name.verified.tsv"
}
pids=()
while IFS=$'\t' read -r name build align url bytes model; do
 if [ "${1:-all}" != all ] && [ "$1" != "$name" ]; then continue; fi
 fetch "$name" "$url" "$bytes" > "inputs/$name.transfer.log" 2>&1 &
 pids+=("$!")
done < <(tail -n +2 track_manifest.tsv)
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
test "$failed" -eq 0
if [ "$(find inputs -maxdepth 1 -name "*.verified.tsv" | wc -l)" -eq 3 ]; then touch inputs/TRACKS_VERIFIED; fi
