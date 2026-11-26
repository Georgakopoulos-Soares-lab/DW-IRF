"""Render the new supplementary panels from the bundled plotting tables."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'paper_data'))
sys.path.insert(0, str(HERE.parent / 'publication_figures'))

from style import ax, clean, fig, folds, label, plt, FONT, SPECIES, SPECIES_NAMES, BLUE as HEATMAP_BLUE
from plot_common import BLUE, GRAY, NEAR_BLACK

sys.path.insert(0, str(HERE.parent / 'scripts' / 'analysis'))
from figure_style import COLORS as REPEAT_COLORS

from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

TEAL = '#1B7F79'
LIGHT_BLUE = '#91A6CE'
GRID = '#E8EDF3'
WHITE = '#FFFFFF'
YOUNG, OLD = BLUE, LIGHT_BLUE
CALLSET_COLORS = [BLUE, BLUE, BLUE, TEAL, '#6D5688']
AGE_COLORS = [BLUE, BLUE, BLUE, BLUE, BLUE, TEAL]
APES_PANEL_WIDTH_MM = 159.1
APES_HEATMAP_WIDTHS_MM = {'S5B': 85, 'S5C': 72.1}
ERR = dict(ecolor=NEAR_BLACK, elinewidth=.7, capsize=2, capthick=.7)
THIN_ERR = ERR | {'elinewidth': .55, 'capsize': 1.8, 'capthick': .55}
plt.rcParams.update({
    'font.family': FONT, 'font.size': 7, 'text.color': NEAR_BLACK,
    'axes.labelcolor': NEAR_BLACK, 'axes.edgecolor': NEAR_BLACK, 'axes.linewidth': .65,
    'axes.labelsize': 7, 'axes.labelpad': 2.8, 'axes.unicode_minus': True,
    'xtick.color': NEAR_BLACK, 'ytick.color': NEAR_BLACK, 'xtick.labelsize': 6.4, 'ytick.labelsize': 6.4,
    'xtick.major.width': .65, 'ytick.major.width': .65, 'legend.fontsize': 6.3,
    'legend.handlelength': 1.45, 'legend.handletextpad': .5, 'legend.columnspacing': 1.4,
    'savefig.bbox': None, 'savefig.pad_inches': 0,

})


def table(name):
    return pd.read_csv(HERE / 'source_data' / f'{name}.tsv', sep='\t', float_precision='round_trip')


def titled_panel(w, h, heading):
    f = fig(w, h)
    label(f, 8, 1.5, heading, fontsize=8, weight='bold')
    return f


def axis(f, x, y, w, h, *, categories=None, grid=None):
    a = ax(f, x, y, w, h)
    clean(a, left=categories is None)
    a.set_axisbelow(True)
    if categories is not None:
        a.set_yticks(np.arange(len(categories)), categories)
        a.set_ylim(len(categories) - .5, -.5)
    if grid:
        a.grid(axis=grid, color=GRID, linewidth=.55)
    return a


def ref(a, value, direction):
    line = a.axvline if direction == 'x' else a.axhline
    line(value, color=GRAY, lw=.72, linestyle=(0, (3, 2)), zorder=2)


def errors(value, lo, hi):
    return np.stack([np.asarray(value) - lo, hi - np.asarray(value)])


def legend(a, columns=2, **kwargs):
    return a.legend(ncol=columns, borderaxespad=0, labelspacing=.35, **kwargs)


def repeatmasker(panel):
    rows = table(panel).sort_values('log2_enrichment', ascending=False)
    is_class = panel == 'S1A'
    w, h = 174, 90 if is_class else 109
    f = titled_panel(w, h, 'RepeatMasker classes' if is_class else 'RepeatMasker families')
    left = 27 if is_class else 37
    a = axis(f, left, 11, 169 - left, h - 24, categories=rows.label, grid='x')
    y = np.arange(len(rows))
    color = np.where(rows.log2_enrichment.ge(0), REPEAT_COLORS['repeat_teal'],
                     REPEAT_COLORS['depletion_gray_green'])
    a.barh(y, rows.log2_enrichment, height=.56, color=color,
           edgecolor=REPEAT_COLORS['ink'], linewidth=.3, zorder=2)
    lo, hi = rows.null_p025_log2_enrichment, rows.null_p975_log2_enrichment
    a.errorbar((lo + hi) / 2, y, xerr=(hi - lo) / 2, fmt='none',
               label='Central 95% shifted-null reference range', zorder=4,
               **(THIN_ERR | {'ecolor': REPEAT_COLORS['ink']}))
    a.set(xlim=(-3.05, 2.75) if is_class else (-3.95, 2.9), xlabel=r'log$_2$ enrichment')
    a.xaxis.label.set_fontsize(8)
    a.tick_params(axis='both', labelsize=7.7)
    ref(a, 0, 'x')
    legend(a, columns=1, loc='lower right', bbox_to_anchor=(1, 1.02), fontsize=7.2)
    return f


def alu():
    f = titled_panel(174, 60, 'Alu by arm length')
    a = axis(f, 21, 11, 147, 36, grid='y')
    data = table('S1C').set_index('cohort')
    lengths = ['200–399', '400–999', '≥1000']
    positions = np.arange(3)
    for i, (identity, label, color) in enumerate([
        ('80–<90', '80–<90% identity', TEAL), ('≥90', '≥90% identity', LIGHT_BLUE),
    ]):
        rows = data.loc[[f'{length};identity_{identity}' for length in lengths]]
        a.bar(positions + (i - .5) * .31, rows.enrichment - 1, bottom=1, width=.27,
              color=color, label=label, zorder=2)
        a.errorbar(positions + (i - .5) * .31, rows.enrichment, fmt='none', zorder=3,
                   yerr=errors(rows.enrichment.to_numpy(), rows.chromosome_ci_low, rows.chromosome_ci_high),
                   **THIN_ERR)
    folds(a, [.0625, .25, 1, 4, 8], axis='y')
    a.set_yticklabels(['1/16×', '1/4×', '1×', '4×', '8×'])
    a.set(ylim=(.05, 10), xticks=positions, xticklabels=['200–399', '400–999', '≥1,000'],
          xlabel='Shorter arm length (bp)', ylabel='Alu enrichment')
    a.tick_params(axis='both', labelsize=7.7)
    a.xaxis.label.set_fontsize(8)
    a.yaxis.label.set_fontsize(8)
    ref(a, 1, 'y')
    a.errorbar([], [], yerr=[], fmt='none', label='95% CI for observed enrichment', **THIN_ERR)
    legend(a, columns=3, loc='lower right', bbox_to_anchor=(1, 1.025), fontsize=7.2)
    return f


def l1_age():
    rows = table('S2A')
    f = titled_panel(79, 94, 'L1 subfamily enrichment')
    a = axis(f, 24, 13, 51, 65, categories=rows.subfamily, grid='x')
    a.barh(np.arange(len(rows)), rows.fold, height=.66,
           color=np.where(rows.ordinal <= 6, YOUNG, OLD),
           xerr=errors(rows.fold.to_numpy(), rows.ci_low, rows.ci_high), error_kw=ERR)
    a.set(xlim=(0, 8), xticks=np.arange(0, 9, 2), xlabel='IR-arm enrichment (observed / expected)')
    ref(a, 1, 'x')
    arrow_x = 7.8 / 79
    a.annotate('', xy=(arrow_x, 1 - 19 / 94), xytext=(arrow_x, 1 - 72 / 94),
               xycoords=f.transFigure, textcoords=f.transFigure, annotation_clip=False,
               arrowprops={'arrowstyle': '-|>', 'lw': .7, 'color': GRAY, 'mutation_scale': 6})
    label(f, 7.8, 13.5, 'Younger', fontsize=6.3, ha='center', color=GRAY)
    label(f, 7.8, 73.5, 'Older', fontsize=6.3, ha='center', color=GRAY)
    handles = [Line2D([], [], color=c, lw=4, label=label)
               for c, label in [(YOUNG, 'Recent: L1HS and L1PA2–6'), (OLD, 'Older: L1PA7–16')]]
    f.legend(handles=handles, loc='lower center', bbox_to_anchor=(.51, .018),
             borderaxespad=0, ncol=2)
    return f


def l1_adjustment():
    rows = table('S2B').set_index('adjustment').loc[['unadjusted', 'chrom;length_bin;div_bin;censat;sd']]
    f = titled_panel(94, 45, 'IR overlap per L1 copy')
    a = axis(f, 16, 11, 74, 24, grid='y')
    for i, (group, color) in enumerate([('recent', YOUNG), ('older', OLD)]):
        values = rows[f'{group}_mean_copy_fraction'] * 100
        bars = a.bar(np.arange(2) + (i - .5) * .32, values, width=.28,
                     color=color, label=group.capitalize())
        a.bar_label(bars, labels=[f'{v:.1f}%' for v in values], padding=1.6, fontsize=6.3)
    a.set(ylim=(0, 64), yticks=[0, 20, 40, 60], xticks=[0, 1],
          xticklabels=['Unadjusted', 'Fully adjusted'], ylabel='Mean copy overlap (%)')
    legend(a, loc='lower right', bbox_to_anchor=(1, 1.04))
    return f


def l1_homology():
    rows = table('S2C').pivot(index='orientation', columns='age_group', values='design_weighted_sequence_support')
    f = titled_panel(94, 46, 'Detectable sequence homology')
    a = axis(f, 16, 11, 74, 24, grid='y')
    x = np.arange(2)
    for i, (name, label, color) in enumerate([('HS/PA2–6', 'Recent', YOUNG), ('PA7–16', 'Older', OLD)]):
        a.bar(x + (i - .5) * .32, rows.loc[['direct', 'inverted'], name] * 100,
              width=.28, color=color, label=label)
    a.set(ylim=(0, 100), yticks=[0, 25, 50, 75, 100], xticks=x,
          xticklabels=['Direct', 'Inverted'], ylabel='Sequence support (%)')
    legend(a, loc='lower right', bbox_to_anchor=(1, 1.04))
    return f


def short_l1_arms():
    rows = table('S2D').sort_values('ordinal')
    f = titled_panel(174, 105, 'Arm counts and coverage at 5 kb')
    age_shade = (rows.ordinal - rows.ordinal.min()) / (rows.ordinal.max() - rows.ordinal.min())
    for left, categories, heading, metric, colors in [
        (17, rows.subfamily, 'Arm occurrences', 'cumulative_arm_fraction', ('#A4BED9', '#557FAD')),
        (98, [''] * len(rows), 'Unique arm coverage', 'cumulative_unique_base_fraction', ('#A7CCBF', '#438E7C')),
    ]:
        a = axis(f, left, 15, 70, 77, categories=categories, grid='x')
        gradient = LinearSegmentedColormap.from_list(metric, colors)
        a.barh(np.arange(len(rows)), rows[metric] * 100, height=.61, color=gradient(age_shade))
        a.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100])
        label(f, left + 35, 10, heading, fontsize=7.3, weight='bold', ha='center')
    label(f, 92.5, 99.2, 'Share captured by arms ≤5 kb (%)', ha='center')
    return f


def confidence(panel):
    heading = 'Confidently callable sequence' if panel == 'S3A' else 'Pairing by breakpoint confidence'
    f = titled_panel(86, 51, heading)
    a = axis(f, 16.5, 10, 65, 25, grid='y')
    if panel == 'S3A':
        rows = table(panel)
        values = rows.mean_confident_fraction * 100
        labels = ['Autosomes', 'Within IR\narms', 'Outside IR\narms']
        colors = [LIGHT_BLUE, BLUE, LIGHT_BLUE]
        ylabel = 'Confidently callable bases (%)'
    else:
        rows = table(panel)
        values = rows.same_ir_paired_arm_individual_mean_fraction * 100
        labels = ['Both', 'One', 'Neither']
        for i, row in enumerate(rows.itertuples()):
            labels[i] += f'\n(n = {row.n_sample_records:,})'
        colors = [BLUE] * 3
        ylabel = 'Paired-arm inversions (%)'
        a.set_xlabel('Confidently callable breakpoints')
    bars = a.bar(np.arange(3), values, width=.66, color=colors)
    a.bar_label(bars, labels=[f'{v:.1f}%' for v in values], padding=2, fontsize=6.65)
    a.set(ylim=(0, 114), yticks=[0, 25, 50, 75, 100], xticks=np.arange(3),
          xticklabels=labels, ylabel=ylabel)
    return f


def positions():
    f = titled_panel(174, 54, 'Breakpoint correspondence')
    a = axis(f, 21, 11, 147, 30, grid='y')
    rows = table('S3C').set_index(['subset', 'unit'])
    units = ['individual_record', 'approximate_allele_equal_weight']
    for i, (subset, label, color) in enumerate([
        ('all_paired', 'All paired', BLUE),
        ('both_cuts_gt10bp_from_arm_edges', 'Both cuts >10 bp from arm edges', LIGHT_BLUE),
    ]):
        data = rows.loc[subset].loc[units]
        value = data.estimate.to_numpy() * 100
        x = np.arange(2) + (i - .5) * .28
        a.bar(x, value, width=.25, color=color, label=label,
              yerr=errors(value, data.ci95_low * 100, data.ci95_high * 100), error_kw=ERR)
        for center, v in zip(x, value):
            a.annotate(f'{v:.2f}%', (center, v), (-5, 3), textcoords='offset points',
                       ha='right', va='bottom', fontsize=6.5)
    a.set(ylim=(0, 15), yticks=[0, 5, 10, 15], xticks=np.arange(2),
          xticklabels=['Individual inversion records', 'Approximate inversion alleles'],
          ylabel='Median discrepancy (%)')
    legend(a, loc='lower right', bbox_to_anchor=(1, 1.04))
    return f


def callsets(panel):
    data = table('S3D-E')
    display_names = ['HPRC PAV confident', 'HPRC PAV all PASS', 'HPRC Sniffles2',
                     'GA4K merged', 'Jung et al. (simple)']
    if panel == 'S3D':
        labels = [f'{label}  ({count:,.0f})' for label, count in zip(display_names, data.n_records)]
        f = titled_panel(112, 60, 'Paired-arm frequencies')
        a = axis(f, 42, 13, 48, 34, categories=labels, grid='x')
        observed = data.observed_fraction * 100
        bars = a.barh(np.arange(5), observed, height=.63, color=CALLSET_COLORS)
        a.bar_label(bars, labels=[f'{v:.1f}%' for v in observed], padding=2.3, fontsize=6.6)
        a.set(xlim=(0, 67), xticks=[0, 20, 40, 60], xlabel='Observed frequency (%)')
        for i, value in enumerate(data.expected_fraction):
            a.text(1.33, i, f'{value * 100:.3f}%', transform=a.get_yaxis_transform(),
                   ha='right', va='center', fontsize=6.8)
        a.text(1.33, 1.04, 'Expected', transform=a.transAxes, ha='right',
               va='bottom', fontsize=6.8, weight='bold')
    else:
        f = titled_panel(60, 60, 'Paired-arm enrichment')
        a = axis(f, 4, 13, 51, 34, categories=[''] * 5, grid='x')
        bars = a.barh(np.arange(5), data.fold - 1, left=1, height=.63, color=CALLSET_COLORS)
        a.bar_label(bars, labels=[f'{v:.0f}×' for v in data.fold], padding=2.2, fontsize=6.6)
        a.set_xscale('log')
        folds(a, [1, 10, 100, 1000], log=False)
        a.set(xlim=(1, 2000), xlabel='Observed / expected')
    return f


def gene_age(panel):
    labels = ['Ancient', 'Eukaryote', 'Metazoan', 'Vertebrate', 'Mammal\n(pre-primate)', 'Primate']
    ages = table('S4A').broad_age_class
    y = np.arange(6)
    if panel == 'S4A':
        rows = table(panel)
        f = titled_panel(86, 65, 'Enrichment by gene age')
        a = axis(f, 25, 12, 56, 40, categories=labels, grid='x')
        a.barh(y - .1, rows.observed_expected_ratio, height=.46, color=AGE_COLORS)
        centers = np.ones(len(rows))
        a.errorbar(centers, y + .24, xerr=errors(centers, rows.null_relative_q025, rows.null_relative_q975),
                   fmt='none', zorder=4, **(ERR | {'ecolor': GRAY}))
        a.set(xlim=(0, 2), xticks=[0, .5, 1, 1.5, 2], xlabel='IR-arm enrichment (observed / expected)')
        ref(a, 1, 'x')
    else:
        rows = table(panel).set_index('broad_age_class').loc[ages]
        f = titled_panel(86, 65, 'Gene-body length by age')
        a = axis(f, 7, 12, 73, 40, categories=[''] * 6, grid='x')
        a.barh(y, rows.median_bp / 1000, height=.52, color=AGE_COLORS,
               xerr=errors(rows.median_bp.to_numpy() / 1000, rows.q25_bp / 1000, rows.q75_bp / 1000),
               error_kw=ERR)
        a.set(xlim=(0, 105), xticks=[0, 25, 50, 75, 100], xlabel='Median gene-body length (kb)')
    return f


def conservation():
    tracks = ['primate17', 'mammal241', 'vertebrate100']
    rows = table('S4C').set_index('track').loc[tracks]
    assert rows.loci_paired.eq(16134).all()
    f = titled_panel(174, 56, 'Arm and spacer conservation')
    a = axis(f, 22, 11, 146, 34, grid='y')
    x = np.arange(3)
    a.bar(x - .16, rows.arm, width=.29, color=BLUE, label='IR arms')
    a.bar(x + .16, rows.spacer, width=.29, color=LIGHT_BLUE, label='Spacers')
    a.set(ylim=(0, .14), yticks=[0, .04, .08, .12], ylabel='Mean phyloP score',
          xticks=x, xticklabels=['Primate', 'Mammalian', 'Vertebrate'])
    legend(a, loc='lower right', bbox_to_anchor=(1, 1.04))
    return f


def ape_histogram(panel):
    rows = table(panel)
    first = rows[rows.species.eq(SPECIES[0])].sort_values('bin')
    for _, group in rows.groupby('species'):
        assert np.array_equal(group.sort_values('bin')[['bin_low', 'bin_high']].to_numpy(),
                              first[['bin_low', 'bin_high']].to_numpy())
        assert np.isclose(group.fraction_calls.sum(), 1)
    values = rows.pivot(index='species', columns='bin', values='fraction_calls').loc[SPECIES].to_numpy()
    edges = np.log10(1 + np.r_[first.bin_low.to_numpy(), first.bin_high.iloc[-1]])
    nonzero = np.flatnonzero(values.sum(axis=0) > 0)
    cmap = LinearSegmentedColormap.from_list('apeFraction', [WHITE, '#86b1bd', HEATMAP_BLUE])
    show_species = panel == 'S5B'
    if show_species:
        ticks = [1000, 10000, 100000, 1000000]
        tick_labels = ['1 kb', '10 kb', '100 kb', '1 Mb']
        xlabel = 'Mean arm length'
        heading = 'Arm length across apes'
    else:
        ticks = [0, 10, 1000, 100000, 10000000]
        tick_labels = ['0', '10 bp', '1 kb', '100 kb', '10 Mb']
        xlabel = 'Spacer length'
        heading = 'Spacer length across apes'
    f = titled_panel(APES_HEATMAP_WIDTHS_MM[panel], 56, heading)
    a = axis(f, 27 if show_species else 4.5, 11, 55 if show_species else 53, 33,
             categories=SPECIES_NAMES if show_species else [''] * len(SPECIES))
    mesh = a.pcolormesh(edges, np.arange(8) - .5, values * 100, cmap=cmap,
                        norm=PowerNorm(.48, vmin=0, vmax=22), shading='flat',
                        edgecolors='face', linewidth=.08, antialiased=False)
    a.set(xlim=(min(edges[nonzero[0]], np.log10(1 + ticks[0])), edges[nonzero[-1] + 1]),
          xticks=np.log10(1 + np.asarray(ticks)), xticklabels=tick_labels, xlabel=xlabel)
    a.set_ylim(6.5, -.5)
    a.tick_params(axis='both', labelsize=7)
    if not show_species:
        cax = ax(f, 60, 11, 2, 33)
        cb = f.colorbar(mesh, cax=cax, ticks=[0, 5, 10, 20], format='%g%%')
        cb.ax.tick_params(labelsize=6.2, length=1.6, pad=1.4)
        cb.outline.set_visible(False)
        label(f, 70.2, 27.5, 'Calls per bin (%)', rotation=270,
              ha='center', va='center', fontsize=6.3)
    return f


PLOTS = {
    'S1A': lambda: repeatmasker('S1A'), 'S1B': lambda: repeatmasker('S1B'),
    'S1C': alu, 'S2A': l1_age, 'S2B': l1_adjustment, 'S2C': l1_homology,
    'S2D': short_l1_arms,
    'S3A': lambda: confidence('S3A'), 'S3B': lambda: confidence('S3B'), 'S3C': positions,
    'S3D': lambda: callsets('S3D'), 'S3E': lambda: callsets('S3E'),
    'S4A': lambda: gene_age('S4A'), 'S4B': lambda: gene_age('S4B'), 'S4C': conservation,
    'S5B': lambda: ape_histogram('S5B'), 'S5C': lambda: ape_histogram('S5C'),
}


def render_panels(destination):
    for panel, plot in PLOTS.items():
        f = plot()
        for extension in ('pdf', 'svg'):
            f.savefig(destination / f'{panel}.{extension}', bbox_inches=None, facecolor=WHITE)
        plt.close(f)
