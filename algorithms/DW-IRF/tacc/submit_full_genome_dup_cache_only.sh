#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export MODE=dup_cache_only
exec "$SCRIPT_DIR/submit_full_genome_mode.sh" dup_cache_only
