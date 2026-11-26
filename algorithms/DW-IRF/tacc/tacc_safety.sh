#!/usr/bin/env bash

# Shared safety helpers for Vista/TACC DW-IRF jobs. This file is sourced by
# batch scripts; it intentionally avoids changing scanner semantics.

dwirf_bool() {
  case "${1:-0}" in
    1|true|TRUE|yes|YES|on|ON) return 0 ;;
    *) return 1 ;;
  esac
}

dwirf_realpath() {
  local path="$1"
  python3 - "$path" <<'PY'
import os, sys
print(os.path.abspath(os.path.expanduser(sys.argv[1])))
PY
}

dwirf_init_scratch_policy() {
  if [[ -z "${DW_IRF_SCRATCH_ROOT:-}" ]]; then
    if [[ -z "${SCRATCH:-}" ]]; then
      echo "DW-IRF error: SCRATCH is unset; set DW_IRF_SCRATCH_ROOT to a scratch filesystem." >&2
      return 2
    fi
    DW_IRF_SCRATCH_ROOT="$SCRATCH/repeat_finder"
  fi
  DW_IRF_RUN_GROUP="${DW_IRF_RUN_GROUP:-dwirf_${SLURM_JOB_ID:-manual}_$(date +%Y%m%d_%H%M%S)}"
  DW_IRF_RUN_ROOT="${DW_IRF_RUN_ROOT:-$DW_IRF_SCRATCH_ROOT/$DW_IRF_RUN_GROUP}"
  DW_IRF_COPY_COMPACT_TO_WORK="${DW_IRF_COPY_COMPACT_TO_WORK:-0}"
  DW_IRF_KEEP_BULKY_DIAGNOSTICS="${DW_IRF_KEEP_BULKY_DIAGNOSTICS:-0}"
  DW_IRF_VERBOSE_SHARED_CACHE_AUDIT="${DW_IRF_VERBOSE_SHARED_CACHE_AUDIT:-0}"
  DW_IRF_KEEP_RAW_STDOUT="${DW_IRF_KEEP_RAW_STDOUT:-0}"
  DW_IRF_KEEP_ALIGNIN_CANDIDATES="${DW_IRF_KEEP_ALIGNIN_CANDIDATES:-0}"
  DW_IRF_KEEP_ALIGNOUT_CALLS="${DW_IRF_KEEP_ALIGNOUT_CALLS:-0}"
  DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV="${DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV:-0}"
  DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV="${DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV:-0}"
  DW_IRF_LOG_TAIL_LINES="${DW_IRF_LOG_TAIL_LINES:-5000}"
  DW_IRF_MAX_LOG_MB="${DW_IRF_MAX_LOG_MB:-25}"
  DW_IRF_MIN_FREE_SCRATCH_GB="${DW_IRF_MIN_FREE_SCRATCH_GB:-200}"
  DW_IRF_MAX_CONCURRENT_D="${DW_IRF_MAX_CONCURRENT_D:-4}"
  DW_IRF_DRY_RUN="${DW_IRF_DRY_RUN:-0}"
  export DW_IRF_SCRATCH_ROOT DW_IRF_RUN_GROUP DW_IRF_RUN_ROOT
  export DW_IRF_COPY_COMPACT_TO_WORK DW_IRF_KEEP_BULKY_DIAGNOSTICS
  export DW_IRF_VERBOSE_SHARED_CACHE_AUDIT DW_IRF_KEEP_RAW_STDOUT
  export DW_IRF_KEEP_ALIGNIN_CANDIDATES DW_IRF_KEEP_ALIGNOUT_CALLS
  export DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV
  export DW_IRF_LOG_TAIL_LINES DW_IRF_MAX_LOG_MB DW_IRF_MIN_FREE_SCRATCH_GB
  export DW_IRF_MAX_CONCURRENT_D DW_IRF_DRY_RUN
}

dwirf_path_is_under() {
  local path root
  path="$(dwirf_realpath "$1")"
  root="$(dwirf_realpath "$2")"
  [[ "$path" == "$root" || "$path" == "$root"/* ]]
}

dwirf_assert_scratch_path() {
  local label="$1"
  local path="$2"
  local real
  real="$(dwirf_realpath "$path")"
  if [[ "$real" == /work/* ]]; then
    echo "DW-IRF error: $label must not be under /work: $real" >&2
    return 2
  fi
  if dwirf_path_is_under "$real" "$DW_IRF_SCRATCH_ROOT"; then return 0; fi
  if [[ -n "${SCRATCH:-}" ]] && dwirf_path_is_under "$real" "$SCRATCH"; then return 0; fi
  if [[ -n "${TMPDIR:-}" ]] && dwirf_path_is_under "$real" "$TMPDIR"; then return 0; fi
  if [[ "$real" == /scratch/* || "$real" == /tmp/* || "$real" == /var/tmp/* || "$real" == /private/tmp/* ]]; then return 0; fi
  echo "DW-IRF error: $label must be under scratch/TMPDIR, got: $real" >&2
  return 2
}

dwirf_check_scratch_space() {
  local path="$1"
  mkdir -p "$path"
  local avail_kb avail_gb
  avail_kb=$(df -Pk "$path" | awk 'NR==2 {print $4}')
  avail_gb=$((avail_kb / 1024 / 1024))
  echo "DW-IRF scratch_free_gb=$avail_gb path=$path min_required_gb=$DW_IRF_MIN_FREE_SCRATCH_GB"
  if (( avail_gb < DW_IRF_MIN_FREE_SCRATCH_GB )); then
    echo "DW-IRF error: insufficient scratch space ($avail_gb GB < $DW_IRF_MIN_FREE_SCRATCH_GB GB)" >&2
    return 2
  fi
}

dwirf_allocated_mem_mb() {
  if [[ -n "${SLURM_MEM_PER_NODE:-}" && "$SLURM_MEM_PER_NODE" != "0" ]]; then
    echo "$SLURM_MEM_PER_NODE"
  elif [[ -n "${SLURM_MEM_PER_CPU:-}" && "$SLURM_MEM_PER_CPU" != "0" ]]; then
    echo $((SLURM_MEM_PER_CPU * ${SLURM_CPUS_ON_NODE:-${CPUS_PER_TASK:-1}}))
  else
    echo 0
  fi
}

dwirf_estimate_mmap_bytes() {
  local records="$1"
  # Conservative: record struct plus hash/link/header slack.
  echo $((records * 192 + 64 * 1024 * 1024))
}

dwirf_configure_mmap() {
  local batch_id="${1:-${SLURM_JOB_ID:-manual}}"
  DW_IRF_SHARED_MMAP_PREALLOC_MB="${DW_IRF_SHARED_MMAP_PREALLOC_MB:-}"
  if [[ -n "$DW_IRF_SHARED_MMAP_PREALLOC_MB" ]]; then
    DW_IRF_SHARED_MMAP_MAX_RECORDS=$((DW_IRF_SHARED_MMAP_PREALLOC_MB * 1024 * 1024 / 192))
  else
    DW_IRF_SHARED_MMAP_MAX_RECORDS="${DW_IRF_SHARED_MMAP_MAX_RECORDS:-500000}"
  fi
  if (( DW_IRF_SHARED_MMAP_MAX_RECORDS < 1 )); then DW_IRF_SHARED_MMAP_MAX_RECORDS=1; fi
  DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY="${DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY:-$DW_IRF_SHARED_MMAP_MAX_RECORDS}"
  if [[ -z "${DW_IRF_SHARED_MMAP_PATH:-}" && -z "${DW_IRF_SHARED_IR_CACHE_MMAP_PATH:-}" ]]; then
    local mmap_root="${TMPDIR:-}"
    if [[ -z "$mmap_root" ]]; then
      mmap_root="$DW_IRF_RUN_ROOT/mmap_cache"
    fi
    mkdir -p "$mmap_root"
    DW_IRF_SHARED_MMAP_PATH="$mmap_root/dwirf_mmap_${SLURM_JOB_ID:-manual}_${batch_id}.bin"
  fi
  DW_IRF_SHARED_IR_CACHE_MMAP_PATH="${DW_IRF_SHARED_IR_CACHE_MMAP_PATH:-${DW_IRF_SHARED_MMAP_PATH:-}}"
  DW_IRF_SHARED_MMAP_PATH="$DW_IRF_SHARED_IR_CACHE_MMAP_PATH"
  dwirf_assert_scratch_path "shared mmap path" "$DW_IRF_SHARED_MMAP_PATH"

  local mmap_bytes alloc_mb workers worker_mb total_mb limit_mb
  mmap_bytes="$(dwirf_estimate_mmap_bytes "$DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY")"
  workers="${DW_IRF_MAX_CONCURRENT_D:-${RUN_PARALLELISM:-1}}"
  worker_mb="${DW_IRF_ESTIMATED_WORKER_MB:-4096}"
  total_mb=$((mmap_bytes / 1024 / 1024 + workers * worker_mb))
  alloc_mb="$(dwirf_allocated_mem_mb)"
  echo "DW-IRF mmap_max_records=$DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY estimated_mmap_bytes=$mmap_bytes expected_workers=$workers estimated_total_mb=$total_mb allocated_mb=$alloc_mb"
  if (( alloc_mb > 0 )); then
    limit_mb=$((alloc_mb * 75 / 100))
    if (( total_mb > limit_mb )); then
      echo "DW-IRF error: estimated memory $total_mb MB exceeds 75% of allocation $limit_mb MB" >&2
      return 2
    fi
  fi
  export DW_IRF_SHARED_MMAP_PATH DW_IRF_SHARED_MMAP_MAX_RECORDS
  export DW_IRF_SHARED_IR_CACHE_MMAP_PATH DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY
}

dwirf_write_env_snapshot() {
  local out="$1"
  env | awk -F= '$1 ~ /^(DW_IRF|SLURM|TACC|SCRATCH|TMPDIR|REPO_ROOT|OUTPUT|MODE|CHROM|RUN_PARALLELISM)/ {print}' | sort > "$out"
}
