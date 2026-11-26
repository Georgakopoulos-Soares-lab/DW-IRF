#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="${REPO_ROOT:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP_ROOT="${EXP_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/full_genome_sweep_hg38_p32_20260730}"
CHROM_DIR="${CHROM_DIR:-$EXP_ROOT/chromosomes}"
LOG_DIR="$EXP_ROOT/logs"
CHROMS="${CHROMS:-chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY}"
PARALLEL_DOWNLOADS="${PARALLEL_DOWNLOADS:-4}"
SIZES="$REPO_ROOT/data/hg38/hg38.chrom.sizes"

mkdir -p "$CHROM_DIR" "$LOG_DIR"
printf "%s\n" $CHROMS > "$EXP_ROOT/chromosomes.txt"

if [[ ! -s "$SIZES" ]]; then
  echo "Missing hg38 chrom sizes: $SIZES" >&2
  exit 2
fi

download_one() {
  local chrom="$1"
  local url="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/${chrom}.fa.gz"
  local out="$CHROM_DIR/${chrom}.hs1.fa"
  local tmp_gz="$CHROM_DIR/${chrom}.fa.gz.tmp"
  local tmp_fa="$out.tmp"
  local expected observed line_width
  expected=$(awk -v c="$chrom" '$1==c {print $2}' "$SIZES")
  if [[ -z "$expected" ]]; then
    echo "No hg38 size entry for $chrom" >&2
    return 2
  fi
  if [[ -s "$out" ]]; then
    observed=$(awk 'BEGIN{n=0} !/^>/ {gsub(/[[:space:]]/,""); n+=length($0)} END{print n+0}' "$out")
    if [[ "$observed" == "$expected" ]]; then
      printf "%s\texists\t%s\n" "$chrom" "$observed"
      return 0
    fi
    echo "Existing $out length=$observed expected=$expected; replacing" >&2
    rm -f "$out" "$out.fai"
  fi
  curl -L --fail --retry 3 --retry-delay 5 "$url" -o "$tmp_gz"
  gzip -dc "$tmp_gz" > "$tmp_fa"
  observed=$(awk 'BEGIN{n=0} !/^>/ {gsub(/[[:space:]]/,""); n+=length($0)} END{print n+0}' "$tmp_fa")
  if [[ "$observed" != "$expected" ]]; then
    echo "Length mismatch for $chrom: observed=$observed expected=$expected" >&2
    return 3
  fi
  mv "$tmp_fa" "$out"
  rm -f "$tmp_gz"
  line_width=$(awk '!/^>/ && length($0)>0 {print length($0); exit}' "$out")
  if [[ -z "$line_width" || "$line_width" == "0" ]]; then line_width=50; fi
  printf "%s\t%s\t0\t%s\t%s\n" "$chrom" "$observed" "$line_width" "$((line_width + 1))" > "$out.fai"
  printf "%s\tdownloaded\t%s\n" "$chrom" "$observed"
}
export -f download_one
export CHROM_DIR SIZES

xargs -n 1 -P "$PARALLEL_DOWNLOADS" bash -c 'download_one "$0"' < "$EXP_ROOT/chromosomes.txt" \
  | tee "$LOG_DIR/download_hg38_chromosomes.log"

python3 - "$CHROM_DIR" "$SIZES" $CHROMS <<'PY'
from pathlib import Path
import sys

chrom_dir = Path(sys.argv[1])
sizes_path = Path(sys.argv[2])
chroms = sys.argv[3:]
sizes = {}
for line in sizes_path.read_text().splitlines():
    if line.strip():
        chrom, size = line.split("\t")[:2]
        sizes[chrom] = int(size)
bad = []
for chrom in chroms:
    fasta = chrom_dir / f"{chrom}.hs1.fa"
    if not fasta.exists():
        bad.append(f"{chrom}:missing_fasta")
        continue
    n = 0
    with fasta.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                n += len(line.strip())
    if n != sizes.get(chrom):
        bad.append(f"{chrom}:length_{n}_expected_{sizes.get(chrom)}")
    if not (Path(str(fasta) + ".fai")).exists():
        bad.append(f"{chrom}:missing_fai")
if bad:
    raise SystemExit("HG38_FASTA_PREFLIGHT_FAILED\n" + "\n".join(bad))
print(f"HG38_FASTA_PREFLIGHT_OK\tchromosomes={len(chroms)}")
PY
