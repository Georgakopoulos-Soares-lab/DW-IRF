# DW-IRF usage details

The [main README](../../README.md) covers a single distance window. The C implementation is in `full_source/`, and `run_dw_irf.py` builds and runs it. The `run_dw_irf_local.sh` wrapper supports the older environment-variable interface.

## Distance sweeps

The dense sweep runs one scanner process per D value. Supply a single-record chromosome FASTA with its matching `CHROM` name. The compact postprocessor compares coordinates within the same sequence and repeat orientation. A file of one integer D per line can be supplied with `D_VALUES_FILE` in place of `D_START`, `D_END` and `D_STEP`.

This local example uses two overlapping windows and two workers. It requires Bash, `xargs`, and Python's SQLite extension with R-tree support. It stores run files outside the repository.

```sh
scratch=$(mktemp -d)
CHROM=perfect FASTA="$PWD/examples/perfect.fa" \
D_START=379 D_END=380 D_STEP=1 W=25 INTERVAL_SIZE=100 MIN_REPORT_ARM=100 \
RUN_PARALLELISM=2 DW_IRF_MAX_CONCURRENT_D=2 DW_IRF_SCRATCH_ROOT="$scratch" \
OUTPUT_ROOT="$scratch/sweep" DW_IRF_MIN_FREE_SCRATCH_GB=0 \
DW_IRF_SHARED_MMAP_MAX_RECORDS=3000 \
bash algorithms/DW-IRF/tacc/run_dense_parallel_shared_cache.sh
cat "$scratch/sweep/post_alignout_filter/compact_filter_summary.json"
```

The sweep creates per-D run directories and a compact catalogue under `post_alignout_filter/tables/`. Its arm threshold applies to both arms. The postprocessor exact-deduplicates across windows, then removes a call when both its arms are contained in a better or equal same-orientation call. An overlapping call can survive. The shared cache can suppress a duplicate during scanning, so per-window intermediate counts can vary with scheduling. See [compact postprocessing](tacc/POSTPROCESSING.md).

### Planning whole-genome sweeps

Estimate compute time using the number of chromosomes and distance windows in the chosen grid. Benchmark representative chromosomes and windows with the planned settings before scheduling the full sweep. Measure memory at the intended worker count, because each active window has a scanner process and the shared cache also uses memory. Size scratch storage for reference inputs, per-window intermediates, and consolidated outputs. The demo timings are for one small FASTA and one distance window.

For cluster jobs, set the site account, partition and scratch location and use the Slurm scripts in `tacc/`. The local command above does not submit jobs.

## Scanner settings

- The lagged history admits tuple matches by seed displacement. The extended alignment's length, endpoints and spacer can differ from the seed displacement.
- `DW_IRF_CHAIN_FILTER_MODE` selects `legacy`, `relaxed` or `aggressive` pre-alignment filtering. The selected mode and shared-cache settings are written to run metadata. Use a separate shared mmap file per sequence and sweep.
- The scorer accepts legacy `MaxLength MaxLoop` positional arguments for older runs. `MaxLength` affects the internal alignment buffer. The legacy report-length and report-loop cleanup filters are disabled.
- Custom evidence intervals recompute RNKP and delta and use the nearest built-in frequent-center ratio. The manuscript's human production profile used the built-in 1,200 bp interval.
- The inherited C filename buffers accept FASTA paths shorter than 260 bytes and basenames shorter than 132 bytes. Shorten the path if the scanner reports a filename length error.

## Tests

```sh
python3 algorithms/DW-IRF/tacc/test_contained_filter.py
python3 algorithms/DW-IRF/tacc/test_compact_stream_filter.py
bash algorithms/DW-IRF/tacc/test_collect_completed_primate_species.sh
```

The compressed collector test also requires `zstd`.
