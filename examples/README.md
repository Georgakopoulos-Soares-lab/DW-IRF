# Synthetic FASTA examples

The three FASTAs use an artificial 240 bp left arm and a reverse-complement right arm. Both arms are surrounded by short artificial flanks. The separator is 140 or 12,000 `N` bases. The imperfect example has five single-base substitutions in the right arm. These files contain generated sequence.

| File | Target D | Left arm | Right arm | Identity |
| --- | ---: | --- | --- | ---: |
| `perfect.fa` | 380 | 32–271 | 412–651 | 100% |
| `imperfect.fa` | 380 | 32–271 | 412–651 | 97.9167% |
| `long_spacer.fa` | 12240 | 32–271 | 12272–12511 | 100% |

Use `--W 25 --interval-size 100` with each. The coordinates above are 1-based and inclusive.
