"""Scoped edits to original plotting cells. All other source lines run unchanged."""
from textwrap import dedent

def replace(code, old, new):
    if code.count(old) != 1:
        raise ValueError(f'Expected one original match for {old!r}, found {code.count(old)}')
    return code.replace(old, new)

def modify(code, *pairs):
    for old,new in pairs:
        code=replace(code, old, new)
    return code

def coverage(i, code):
    if i==5:
        return replace(code, 'return CHROMS + ["Genome"]',
                       'return [c.removeprefix("chr") for c in CHROMS] + ["Genome"]')
    if i==6:
        return modify(code,
            ('fig, ax = plt.subplots(figsize=(13, 4))','fig, ax = plt.subplots(figsize=(13, 3.05))'),
            ('x = np.arange(len(labels)); width = 0.34',
             'x = np.arange(len(labels), dtype=float); x[-1] += 0.55; width = 0.34'),
            ('genome_bar = ax.bar(x[-1] + offset, values[-1], width, color=color)',
             'genome_x = x[-1] + np.copysign(.45, offset)\n'
             '    genome_bar = ax.bar(genome_x, values[-1], width, color=color, hatch="///", edgecolor="white", linewidth=0)'),
            ('# annotate_genome_bar(ax, genome_bar[0], ".2f")',
             'annotate_genome_bar(ax, genome_bar[0], y_offset=5 if offset > 0 else 2)'),
            ('ax.set_xlabel("")','ax.set_xlabel("Chromosomes", fontsize=16)'),
            ('ax.set_ylabel("IR arms coverage (%)", fontsize=18, labelpad=8)',
             'ax.set_ylabel("IR-arm coverage (%)", fontsize=16, labelpad=8)'),
            ('ax.set_xticklabels(labels, fontsize=16, rotation=45, ha="right")',
             'ax.set_xticklabels(labels, fontsize=14, rotation=0)'),
            ('ax.legend(frameon=False, loc="upper left", fontsize=16)',
             'ax.set_xlim(-.48, x[-1] + 1.15)\nax.set_ylim(0, 81)\nax.legend(frameon=False, loc="upper left", fontsize=15)'))
    if i==8:
        return modify(code,
            ('ax.set_xticklabels(tick_labels, fontsize=16, rotation=45, ha="right")',
             'ax.set_xticklabels(tick_labels, fontsize=10.5, rotation=0)'),
            ('ax.set_ylabel("IR arm coverage %", fontsize=18)',
             'ax.set_ylabel("IR-arm coverage (%)", fontsize=16)'),
            ('ax.tick_params(axis="x", rotation=90)','ax.set_xlim(0, cursor)'),
            ('bbox_to_anchor=(0.15, 1.0)','bbox_to_anchor=(0.02, 1.0)'))
    if i==9:
        return modify(code,
            ('fig, ax = plt.subplots(figsize=(13, 4))','fig, ax = plt.subplots(figsize=(13, 3.55))'),
            ('x = np.arange(len(labels))','x = np.arange(len(labels), dtype=float); x[-1] += 0.55'),
            ('ax.set_xlabel("")','ax.set_xlim(-.49, x[-1] + 1.15)\nax.set_xlabel("Chromosomes", fontsize=16)'),
            ('ax.set_ylabel("Mirror-arm coverage (%)", fontsize=18, labelpad=8)',
             'ax.set_ylabel("Mirror coverage (%)", fontsize=14, labelpad=7)'),
            ('ax.set_xticklabels(labels, fontsize=16, rotation=45, ha="right")',
             'ax.set_xticklabels(labels, fontsize=14, rotation=0)'))
    return code

def benchmark(i,code):
    if i==5:
        return modify(code,
            ('ax.plot(part.max_spacer_kb, part.runtime_hours, "-", color=color)',
             'ax.plot(observed.max_spacer_kb, observed.runtime_hours, "-", color=color)'),
            ('marker="^", s=37, color=color','marker="^", s=37, facecolors="white", edgecolors=color'),
            ('label="IRF original"','label="IRF (1 process; slope 2.06)"'),
            ('label="24 hr timeout IRF original"','label="24-hour IRF timeout", markerfacecolor="white"'),
            ('label="DW-IRF"','label="DW-IRF (8 workers; slope 0.98)"'),
            ('ax.legend(handles=legend_handles, loc="upper left", fontsize=15, frameon=False)',
             'ax.legend(handles=legend_handles, loc="upper left", fontsize=9.1, frameon=False)\n'
             'endpoint = runtime.loc[runtime.method.eq("DW-IRF")].sort_values("max_spacer_kb").iloc[-1]\n'
             'ax.annotate(f"{endpoint.runtime_hours:.2f} h", (endpoint.max_spacer_kb, endpoint.runtime_hours), '
             'xytext=(-2, 6), textcoords="offset points", ha="right", fontsize=10, color=BLUE)'))
    if i==6:
        return modify(code,
            ('ax.plot(part.max_spacer_kb, part.peak_rss_gb, "-", color=color)',
             'ax.plot(observed.max_spacer_kb, observed.peak_rss_gb, "-", color=color)'),
            ('marker="^", s=37, color=color','marker="^", s=37, facecolors="white", edgecolors=color'),
            ('label="24 hr timeout\\nIRF original"','label="IRF through timeout", markerfacecolor="white"'))
    if i==7:
        return replace(code, 'fig.tight_layout()', dedent('''\
            ax.set_xticks(parallel.workers)
            last = parallel.sort_values("workers").iloc[-1]
            ax.annotate(f"{last.speedup:.2f}×", (last.workers, last.speedup),
                        xytext=(-5, -13), textcoords="offset points", ha="right", fontsize=10, color=BLUE)
            fig.tight_layout()'''))
    return code

def curated(i,code):
    if i==6:
        return modify(code.replace('label="hg38"', 'label="GRCh38-Y"').replace('label="T2T"','label="HG002 T2T-Y"'),
            ('label="T2T P1"','label="HG002 P1"'))
    return code

def catalog(i,code):
    if i==5:
        code=modify(code,
            ('fig, axes = plt.subplots(3, 1, figsize=(13, 6), sharex=True)',
             'fig, axes = plt.subplots(2, 1, figsize=(13, 3.85), sharex=True)'),
            ('axes[0].bar(x, data.n_retained_calls/1e6, color=ORANGE)\naxes[0].set_ylabel("Retained calls\\n(millions)", fontsize=17)\n',''))
        code=code.replace('axes[1]','axes[0]').replace('axes[2]','axes[1]')
        code=replace(code,'fig.tight_layout()', 'axes[1].tick_params(axis="x", labelrotation=0, labelsize=13)\nfig.tight_layout()')
    return code

def context(i,code):
    if i==8:
        return modify(code,
            ('fig, ax = plt.subplots(figsize=(14, 4))','fig, ax = plt.subplots(figsize=(13, 3.1))'),
            ('linewidth=1.0,\n    zorder=4','linewidth=1.6,\n    zorder=4'),
            ('yticklabels=consolidated.question,',
             'yticklabels=consolidated.annotation.map({"exon":"Exons", "gene_body":"Gene bodies", "intron":"Introns", "intergenic":"Intergenic", "repeat_any":"RepeatMasker"}),'),
            ('fontsize=19','fontsize=15'),
            ('labelsize=19, pad=6','labelsize=14, pad=4'),
            ('labelsize=19, pad=8','labelsize=14, pad=5'),
            ('save(fig, OUT, "consolidated_enrichment")',dedent('''\
                endpoint = np.r_[consolidated.null_p025_log2_enrichment, consolidated.null_p975_log2_enrichment]
                ax.scatter(endpoint, np.tile(y, 2), marker="|", color=NEAR_BLACK, s=28, zorder=5)
                save(fig, OUT, "consolidated_enrichment")''')))
    return code

def small_mutations(i,code):
    if i==6:
        code=code.replace("y,'|',color=GRAY,markersize=5","y,'|',color=NEAR_BLACK,markersize=7,zorder=5")
        return modify(code,
            ('color=GRAY,linewidth=1.1','color=NEAR_BLACK,linewidth=1.5,zorder=4'),
            ('xlabel="Mutation Enrichment in IR arms (log2)"','xlabel="Mutation enrichment (log2)"'))
    return code

def cna(i,code):
    if i==6:
        return code.replace('color=color,linewidth=1,zorder=4','color=color,linewidth=1.55,zorder=4').replace('markersize=5,zorder=4','markersize=6,zorder=4')
    if i==7:
        return modify(code,
            ('ax.legend(frameon=False, fontsize=15, loc="upper center")',
             'ax.legend(frameon=False, fontsize=14, loc="upper center", bbox_to_anchor=(.46,.97))'),
            ('COUNT_LABEL_PAD = 10','COUNT_LABEL_PAD = 7'),
            ('fig, ax = plt.subplots(figsize=(7, 5))','fig, ax = plt.subplots(figsize=(7, 4.25))'))
    if i==8:
        return modify(code.replace('linewidth=1.2, zorder=4','linewidth=1.6, zorder=4'),
            ('fig, ax = plt.subplots(figsize=(7, 3.5))','fig, ax = plt.subplots(figsize=(7, 2.5))'),
            ('TCGA CNA breakpoint-category enrichment','CNA breakpoint enrichment'),
            ("ax.set_ylabel('Observed / circular-null mean', fontsize=15)",
             "ax.set_ylabel('Observed / null', fontsize=14)"),
            ('max(high.max(), 1)*1.28','max(high.max(), 1)*1.40'))
    if i==9:
        return modify(code,
            ('title="Breakpoints in IR arms", ylabel="Observed / Null", xlabel=LENGTH_AXIS_LABEL',
             'title="Breakpoints in IR arms", ylabel="Observed / shifted null", xlabel="CNA segment length (Mb)"'),
            ('alpha=0.2, linewidth=0','alpha=0.14, linewidth=0'),
            ('marker="o", linewidth=2, capsize=3','marker="o", linewidth=1.8, elinewidth=1.35, capsize=3'),
            ('ax.legend(frameon=False, fontsize=15)','ax.legend(frameon=False, fontsize=12, loc="upper left")'))
    return code

def sv(i,code):
    if i==5:
        return code.replace('color=color, linewidth=1, zorder=4','color=color, linewidth=1.6, zorder=4').replace('markersize=5, zorder=4','markersize=7, zorder=4')
    if i==6:
        return modify(code,
            ('ax.set_xlabel("")','ax.set_xlabel("")\nax.set_title("Linked SV breakpoint configurations", fontsize=16)'),
            ('label="Null mean"', 'label="Shifted null mean"'),
            ('RATE_LABEL_PAD = 10','RATE_LABEL_PAD = 7'))
    if i==10:
        return modify(code,
            ('ax.set_title("SV homologous-position correspondence", fontsize=15, pad=15)',
             'ax.set_title("Relative breakpoint correspondence", fontsize=15, pad=12)'),
            ('ax.set_ylim(0, 150)','ax.set_ylim(0, 133)'))
    if i==12:
        return modify(code,
            ('fig, ax = plt.subplots(figsize=(5, 4.5))','fig, ax = plt.subplots(figsize=(5.65, 4.65))'),
            ('["Same direction\\n(++ and --)", "Opposite directions\\n(+- and -+)"]',
             '["Same sign\\n(++ and −−)", "Opposite signs\\n(+− and −+)"]'),
            ('ax.set_ylim(0.005, 6000)','ax.set_ylim(0.009, 1250)'),
            ('ax.set_title("SV same-IR paired-arm enrichment by orientation", fontsize=15)',
             'ax.set_title("Same-IR pairing by breakend sign", fontsize=15)'),
            ('bbox_to_anchor=(0.5, 0.85)','bbox_to_anchor=(0.5, 0.89)'))
    return code

def hprc(i,code):
    if i==5:
        return code.replace('linewidth=1, zorder=4','linewidth=1.5, zorder=4')
    if i==7:
        return replace(code,'ax.annotate(f"{value:.2f}", (xi, top)',
                       'ax.annotate(f"{value:.4f}" if value < 0.1 else f"{value:.2f}", (xi, top)')
    if i==13:
        return modify(code,
            ('fig, axes = plt.subplots(2, 1, figsize=(7, 8), sharex=True)',dedent('''\
                fig, axes = plt.subplots(3, 1, figsize=(7, 9.55),
                                         gridspec_kw={"height_ratios":[.82,1,1]})
                overall, axes = axes[0], axes[1:]
                whole = hom[(hom.scope=="genome") & (hom.size_bin=="all_ge_50bp") & (hom.metric=="median_d")].iloc[0]
                whole_null = audit[(audit.size_bin=="all_ge_50bp") & (audit.metric=="median_d")].iloc[0]
                values = np.array([whole.observed_value, whole.null_mean])*100
                bounds = whole_null[["null_mean_MC_CI_2.5", "null_mean_MC_CI_97.5"]].to_numpy(dtype=float)*100
                assert tuple(np.round(values,2)) == (.86,26.98)
                overall.bar([0,1],values,width=.49,color=[OBSERVED_COLOR,NULL_COLOR])
                draw_interval(overall,[1],bounds[:1],bounds[1:])
                for k,value in enumerate(values):
                    overall.annotate(f"{value:.2f}%", (k,max(value,bounds[1]) if k else value),
                                     xytext=(0,4), textcoords="offset points", ha="center", fontsize=14,
                                     weight="bold")
                overall.set(ylim=(0,36),xlim=(-.7,1.7),yticks=[0,10,20,30],
                            xticks=[0,1],xticklabels=["Observed","Shifted null"],ylabel="Mean median offset (%)")
                overall.set_title("Genome-wide correspondence",fontsize=15,pad=6)
                overall.text(.02,.95,f"Empirical P = {whole.empirical_p:.4f}",transform=overall.transAxes,
                             va="top",fontsize=12)''')),
            ('"Median homologous offset"','"Median relative offset by inversion length"'),
            ('"Breakpoints within 5% of homologous arm position"',
             '"Breakpoints within 5% of relative arm position"'),
            ('axes[0].set_xlim(-0.7, 4.6)  # room for the NA label on the empty first bin',
             'for size_ax in axes:\n    size_ax.set_xlim(-.7,4.6)\naxes[0].set_xticks(x, [])'))
    return code

def primate(i,code):
    if i==10:
        return modify(code,
            ('+ [""]','+ ["Genome"]'),
            ('x = np.arange(len(values))','x = np.arange(len(values), dtype=float)\n    x[-1] += 0.95'),
            ('total_bar = ax.bar(x[-1], values[-1], color=NEAR_BLACK, width=0.72)',
             'total_bar = ax.bar(x[-1], values[-1], color=PRIMARY_COLOR, hatch="///", edgecolor="white", linewidth=0, width=0.72)'),
            ('axes[-1].set_xlabel("Primary-assembly chromosome", fontsize=20, labelpad=10)',
             'axes[-1].set_xlabel("Chromosomes", fontsize=20, labelpad=10)'))
    return code

def paired_geometry(i,code):
    if i==8:
        return replace(code,
            'ax.text(position, np.percentile(values, 95) * 1.4, format_bp(median), ha="center", va="bottom", fontsize=12)',
            '''ax.annotate(format_bp(median), (position, np.percentile(values, 95)),
                xytext=({0.82: -4, 1.18: 4}.get(position, 0), 3),
                textcoords="offset points", ha="center", va="bottom", fontsize=12)''')
    return code

EDITS={'benchmark':benchmark,'curated_chry':curated,'ir_coverage':coverage,'ir_catalog':catalog,
       'ir_context':context,'tcga_snv':small_mutations,'tcga_cna':cna,'tcga_sv':sv,
       'hprc_inversions':hprc,'primate_comparison':primate,'paired_ir_geometry':paired_geometry}
