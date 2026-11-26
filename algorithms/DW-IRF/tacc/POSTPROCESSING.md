# DW-IRF compact postprocessing

`collect_chrom_sweep.sh` is the shared chromosome collector used by the human
and non-human primate sweeps. It combines compact task outputs, exact-deduplicates
calls, applies the `>=1 kb` arm threshold, and removes a call only when both arms
are contained in a better or equal same-orientation call.

The default containment engine is `rtree`. It implements the exact four-coordinate
containment query with SQLite's integer R-tree and avoids the dense-bin quadratic
behavior of the original Python list scan. Set
`DW_IRF_CONTAINMENT_ENGINE=legacy-bin` only for regression testing.

Run the equivalence tests with:

```bash
python3 algorithms/DW-IRF/tacc/test_contained_filter.py
python3 algorithms/DW-IRF/tacc/test_compact_stream_filter.py
```

Every output `compact_filter_summary.json` records the containment engine used.
