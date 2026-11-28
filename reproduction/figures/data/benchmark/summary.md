# chrY Runtime Benchmark

## Question

How do original IRF and distance-windowed IRF (DW-IRF) scale as the configured maximum search distance increases, and how effectively does DW-IRF use multiple workers?

## Inputs and parameters

The benchmark used the T2T-CHM13v2 chrY sequence. The configured maximum search distances were 50, 100, 150, 200, 250, 300, 350, and 400 kb. Both methods used scoring parameters `2 7 7 80 10 50` and a maximum repeat length of 100 kb. Original IRF was one process with `MaxLoop` equal to each tested lookback; its tuple-distance parameters were adjusted to cover that lookback. DW-IRF used `D` values spaced every 2,400 bp, `W=1,200`, interval size 1,200 bp, tuple index 3, a shared memory-mapped sequence, and eight workers for the main comparison.

The separate parallelism experiment fixed the maximum search distance at 200 kb and compared 1, 2, 4, and 8 DW-IRF workers. Runtime is wall-clock time. Memory is peak resident set size; DW-IRF totals estimate concurrent child-process memory. Original-IRF runs at 350 and 400 kb are right-censored at a 24-hour timeout.

## Results

At 200 kb, original IRF required 3.295 h while eight-worker DW-IRF required 0.644 h. At 300 kb the corresponding runtimes were 16.295 h and 1.217 h. DW-IRF completed the 350 and 400 kb searches in 1.576 and 1.911 h; original IRF reached the 24-hour timeout at both distances.

At a 200 kb maximum search distance, DW-IRF runtime fell from 4.969 h with one worker to 0.644 h with eight workers, a 7.72-fold speedup and 96.5% parallel efficiency. Estimated peak memory rose from 0.290 to 2.408 GB. The parallel runs recorded 87,756, 87,544, 86,401, and 82,364 output rows at 1, 2, 4, and 8 workers; this benchmark therefore supports runtime and resource claims, not strict output-equivalence claims.

## Interpretation

DW-IRF makes long-distance chromosome-scale searches practical and scales nearly linearly through eight workers in this test. The result is a computational benchmark on one chromosome, not a biological comparison of repeat catalogues.

## Reproduction

`data/` contains the exact plotted summaries. Run `plot.py` from any directory; it writes PDF and 300-DPI PNG figures to `plots/`.
