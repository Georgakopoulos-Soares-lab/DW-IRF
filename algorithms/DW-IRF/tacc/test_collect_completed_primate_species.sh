#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP_ROOT=$(mktemp -d)
trap 'rm -rf "$TMP_ROOT"' EXIT

species="test_species"
chrom="chr1"
output_root="$TMP_ROOT/output"
species_root="$output_root/$species/dup_cache_only/$chrom"
task_root="$species_root/task_outputs/task_1"
work_root="$TMP_ROOT/work/compact_results/$species"
mkdir -p "$task_root" "$species_root/tables" "$work_root"

printf 'species\tassembly_version\tsource\tchromosome\tchromosome_length\n' \
  > "$TMP_ROOT/nuclear.tsv"
printf '%s\ttest\ttest\t%s\t100000\n' "$species" "$chrom" \
  >> "$TMP_ROOT/nuclear.tsv"
printf 'task_id\tspecies\tchrom\tn_d_values\toutput_base\n' \
  > "$TMP_ROOT/manifest.tsv"
printf '1\t%s\t%s\t1\t%s\n' "$species" "$chrom" "$output_root/$species" \
  >> "$TMP_ROOT/manifest.tsv"
cat > "$task_root/task_summary.json" <<'EOF'
{"completed_d_runs": 1, "failed_d_runs": 0}
EOF
printf 'chrom\tleft_start\tleft_end\tright_start\tright_end\tmin_arm_len\n' \
  > "$species_root/tables/all_arm1000_contained_filtered_compact.tsv"
printf 'chr1\t100\t1100\t2100\t3100\t1000\n' \
  >> "$species_root/tables/all_arm1000_contained_filtered_compact.tsv"
cat > "$species_root/compact_filter_summary.json" <<'EOF'
{"final_calls": 1}
EOF

SPECIES="$species" \
REPO_ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)" \
TACC_SCRIPT_DIR="$SCRIPT_DIR" \
EXP_DIR="$TMP_ROOT/work" \
OUTPUT_ROOT="$output_root" \
NUCLEAR_TSV="$TMP_ROOT/nuclear.tsv" \
MANIFEST="$TMP_ROOT/manifest.tsv" \
WORK_RESULTS_ROOT="$work_root" \
PYTHON="${PYTHON:-python3}" \
ZSTD_THREADS=1 \
COPY_CHROM_RESULTS_TO_WORK=0 \
"$SCRIPT_DIR/collect_completed_primate_species.sh"

archive="$work_root/${species}.all_arm1000_contained_filtered_compact.tsv.zst"
summary="$work_root/${species}.compact_catalogue_summary.json"
test -s "$archive"
test -s "$summary"
test ! -e "${archive%.zst}"
zstd -t -q "$archive"
test "$(zstd -dc "$archive" | wc -l | tr -d ' ')" = "2"
grep -q '"final_calls": 1' "$summary"
echo "collector compressed-output test passed"
