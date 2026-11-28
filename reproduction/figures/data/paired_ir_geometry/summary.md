# Paired-IR Geometry in Germline and Cancer Inversions

## Question

What arm lengths and spacer lengths characterize catalogue inverted repeats whose left and right arms are each occupied by one boundary of the same inversion or inversion-compatible rearrangement?

## Cohorts and selection

The HPRC set uses authoritative PAV `SVTYPE=INV` calls on CHM13v2. The TCGA set uses hg38 generic `BND` records restricted to same-strand `++` and `--` breakpoint geometries, which are inversion-compatible but are not authoritative inversion classifications. In both cohorts, source rows come only from the existing same-IR mapping tables: one linked breakpoint is in the left arm and the other is in the right arm of the same catalogue IR. Same-arm and different-IR breakpoint pairs are excluded.

All valid supporting mappings are considered, including secondary IR mappings for events that match more than one catalogue IR. The plot then collapses mappings to unique catalogue IRs so each associated IR has equal geometric weight. `supporting_event_count`, `supporting_sample_count`, and `supporting_mapping_count` retain recurrence information in the plot-input table.

## Geometry

For each associated catalogue IR:

- left arm length = `left_end - left_start`
- right arm length = `right_end - right_start`
- mean arm length = `(left_arm_length + right_arm_length) / 2`
- spacer length = `right_start - left_end`

The comparison uses log-scaled mean-arm and spacer lengths. Dashed lines in the scatter panels mark cohort medians. The distribution panel shows medians and interquartile ranges, with whiskers spanning the 5th to 95th percentiles; more extreme values are retained in the data but not drawn as boxplot points.

## Results

The HPRC set contains 161 unique associated CHM13v2 IRs supported by 2,571 inversion events. Their median mean-arm length is 13.14 kb and median spacer is 181.57 kb. The TCGA inversion-compatible set contains 6,007 unique associated hg38 IRs supported by 31,334 same-strand BND events. Their median mean-arm length is 6.16 kb and median spacer is 330.27 kb.

Thus, in this descriptive comparison, the HPRC-associated IRs have longer typical arms, while the TCGA inversion-compatible IRs have longer typical spacers. This is not a formal cross-cohort test: the cohorts use different genome assemblies, IR catalogues, variant callers, and germline versus somatic ascertainment. The figure characterizes the linked IR substrates rather than attributing the difference to biology alone.

## Files

`data/paired_ir_geometry.tsv` is the exact unique-IR plotting table. `data/geometry_summary.tsv` contains the cohort counts and quartiles. Run `prepare_data.py` to regenerate these tables from the retained mapping outputs, then run `plot.py` to regenerate the PDF and 300-DPI PNG.
