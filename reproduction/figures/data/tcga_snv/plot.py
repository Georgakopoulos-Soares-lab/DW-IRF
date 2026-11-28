#!/usr/bin/env python3
"""Plot TCGA mutation enrichment in native hg38 IR arms and the genome-wide density track."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, CHROMS, GRAY, RED, read, require_finite, save, plt

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def main() -> None:
    # Tissue bars show observed mutation density relative to genome coverage by native hg38 IR arms.
    tissue = read(DATA / "by_tissue.tsv").sort_values("log2_enrichment")
    fig, ax = plt.subplots(figsize=(7.2, max(4.2, 0.28 * len(tissue))))
    y = np.arange(len(tissue))
    ax.barh(y, tissue.log2_enrichment, color=[BLUE if v >= 0 else RED for v in tissue.log2_enrichment])
    require_finite(tissue,['log2_ci95_low','log2_ci95_high'],'TCGA tissue bootstrap intervals')
    ax.hlines(y,tissue.log2_ci95_low,tissue.log2_ci95_high,color=GRAY,linewidth=1.1)
    ax.plot(tissue.log2_ci95_low,y,'|',color=GRAY,markersize=5)
    ax.plot(tissue.log2_ci95_high,y,'|',color=GRAY,markersize=5)
    ax.axvline(0, color=GRAY, linewidth=0.8)
    ax.set(xlabel="log2 mutation enrichment in IR arms", yticks=y, yticklabels=tissue.label)
    ax.set_title('95% patient-bootstrap confidence intervals',fontsize=10)
    save(fig, OUT, "enrichment_by_tissue")

    cancer = read(DATA / "by_cancer.tsv").sort_values("log2_enrichment")
    fig, ax = plt.subplots(figsize=(7.2, max(4.2, 0.23 * len(cancer))))
    y = np.arange(len(cancer))
    labels = cancer["cancer"].astype(str) if "cancer" in cancer else cancer.iloc[:, 0].astype(str)
    ax.barh(y, cancer.log2_enrichment, color=[BLUE if v >= 0 else RED for v in cancer.log2_enrichment])
    require_finite(cancer,['log2_ci95_low','log2_ci95_high'],'TCGA cancer bootstrap intervals')
    ax.hlines(y,cancer.log2_ci95_low,cancer.log2_ci95_high,color=GRAY,linewidth=1.1)
    ax.plot(cancer.log2_ci95_low,y,'|',color=GRAY,markersize=5)
    ax.plot(cancer.log2_ci95_high,y,'|',color=GRAY,markersize=5)
    ax.axvline(0, color=GRAY, linewidth=0.8)
    ax.set(xlabel="log2 mutation enrichment in IR arms", yticks=y, yticklabels=labels)
    ax.set_title('95% patient-bootstrap confidence intervals',fontsize=10)
    save(fig, OUT, "enrichment_by_cancer")

    genome=read(DATA/'genomewide.tsv').iloc[0]
    fig,ax=plt.subplots(figsize=(4.8,3.5))
    ax.bar([0],[genome.fold_enrichment],color=BLUE,width=.5)
    ax.vlines(0,genome.ci95_low,genome.ci95_high,color=GRAY,linewidth=1.2)
    ax.plot([0,0],[genome.ci95_low,genome.ci95_high],'_',color=GRAY,markersize=9)
    ax.axhline(1,color=GRAY,linewidth=.8)
    ax.set(xticks=[0],xticklabels=['All cancers'],ylabel='Mutation enrichment in IR arms',
           title='95% patient-bootstrap confidence interval')
    save(fig,OUT,'genomewide_enrichment')

    # The track concatenates 1-Mb hg38 bins in chromosome order; centromeres are marked.
    bins = read(DATA / "genome_track.tsv")
    offsets, cursor = {}, 0
    for chrom in CHROMS:
        part = bins[bins.chrom.eq(chrom)]
        offsets[chrom] = cursor
        if not part.empty:
            cursor += int(part.bin_end.max())
    bins["x"] = bins.apply(lambda r: offsets.get(r.chrom, 0) + r.bin_start, axis=1)
    fig, ax = plt.subplots(figsize=(11.2, 3.8))
    ax.plot(bins.x / 1e9, bins.log2_mutation_density_enrichment, color=BLUE, linewidth=0.65)
    ax.axhline(0, color=GRAY, linewidth=0.8)
    centers, labels = [], []
    for chrom in CHROMS:
        part = bins[bins.chrom.eq(chrom)]
        if not part.empty:
            centers.append((offsets[chrom] + part.bin_end.max()/2)/1e9); labels.append(chrom.replace("chr", ""))
    ax.set(xlabel="Genome position", ylabel="log2 mutation-density enrichment", xticks=centers, xticklabels=labels)
    save(fig, OUT, "mutation_density_genomewide")


if __name__ == "__main__":
    main()
