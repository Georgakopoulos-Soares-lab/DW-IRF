# Primate case-study paper data

The `primate_case_study` directory contains **C022, C034, C187, C173,
and C004**, the top five from the completed broader-discovery ranking. See
[summary.md](summary.md) for human coordinates, species comparisons, evolutionary
hypotheses, and limitations. Original experiment outputs are preserved.

- `plots/`: one editable PDF and 300-DPI PNG per candidate, combining panel A
  (phylogeny) and panel B (observed architecture). Panel C (human inversion-call
  boundaries) is omitted. Every species row
  names the actual assembly chromosome, including unresolved architecture rows.
- `data/top_candidates.tsv`: human IR metrics, annotations, six species summaries,
  and case-study assessments.
- `data/cross_species_architecture.tsv`: the 30 nonhuman orthology windows,
  catalogue matches, quality states, and tested block-pair evidence.
- `data/architecture_plot_rows.tsv`: exact architecture geometry and distinct
  identity metrics used in the figures; unresolved states are explicit.
- Exact cohort breakpoint coordinates, sample-level mappings and sequence evidence are external research inputs.
- Other TSVs preserve local catalogue calls, human-arm alignments, query metadata,
  sequence validation, both rankings, and existing generic TCGA paired-BND support.
- `data/assembly_context.tsv` and `data/catalogue_manifest.tsv`: existing assembly
  labels and retained-catalogue provenance reused from the primate comparison bundle.


From the repository root:

```bash
python reproduction/figures/data/plotter.py primate_case_study
```

Plotting needs only this bundle's `data/`, the shared `reproduction/figures/data/plot_common.py`,
and the existing analysis environment. To rebuild the subset from completed
experiment outputs, run `assemble_data.py` first. No IRF runs, new annotations,
or new biological inference are performed by packaging or plotting.

Carriers and cut representations are not independent mutation origins. One
detected homologous block or a missing equivalent IR does not establish biological
absence. Catalogue arm identity, block-pair identity, and human-to-block identity
are labeled separately. Human PAV cuts do not resolve junction sequences.
