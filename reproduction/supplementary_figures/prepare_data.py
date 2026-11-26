"""Extract the plotted selections from the manuscript's verified results bundle."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / 'source_data'
REPEATMASKER = '05_repeatmasker'
REPEAT_PLOTTED = HERE.parent / 'experiments/paper_enrichment_analysis_20260909/results'


def prepare(bundle):
    def read(path):
        with bundle.open(path) as source:
            return pd.read_csv(source, sep='\t', float_precision='round_trip')

    def select(path, **filters):
        rows = read(path)
        for column, value in filters.items():
            rows = rows.loc[rows[column].isin(value) if isinstance(value, list) else rows[column].eq(value)]
        return rows.copy()

    def save(panel, rows, count=None):
        if rows.empty or (count is not None and len(rows) != count):
            raise ValueError(f'{panel}: expected {count} rows, got {len(rows)}')
        rows.to_csv(DATA / f'{panel}.tsv', sep='\t', index=False, na_rep='NA')

    classes = pd.read_csv(REPEAT_PLOTTED / 'repeat_class_enrichment.plotted_data.tsv',
                          sep='\t', float_precision='round_trip')
    families = pd.read_csv(REPEAT_PLOTTED / 'repeat_family_enrichment_selected.plotted_data.tsv',
                           sep='\t', float_precision='round_trip')
    new_labels = {'family_LINE__L2': 'LINE / L2', 'family_SINE__Alu': 'SINE / Alu',
                  'family_LTR__ERVL': 'LTR / ERVL'}
    added = select(f'{REPEATMASKER}/hs1_ir_repeat_enrichment.tsv', annotation=list(new_labels))
    null_fields = ['annotation', 'observed_log2_enrichment', 'null_p025_log2_enrichment',
                   'null_p975_log2_enrichment', 'empirical_p_enriched', 'empirical_p_depleted']
    nulls = read(f'{REPEATMASKER}/hs1_ir_repeat_enrichment_permutation_summary.tsv')
    added = added.merge(nulls[null_fields], on='annotation', validate='1:1')
    assert len(added) == 3 and added.log2_enrichment.eq(added.observed_log2_enrichment).all()
    assert not families.annotation.isin(new_labels).any()
    added['label'] = added.annotation.map(new_labels)
    added['direction_p'] = added.empirical_p_enriched.where(added.log2_enrichment.ge(0),
                                                            added.empirical_p_depleted)
    save('S1A', classes, 16)
    save('S1B', pd.concat([families, added[families.columns]], ignore_index=True)
         .sort_values('log2_enrichment'), 21)

    lengths = ['200–399', '400–999', '≥1000']
    identities = ['80–<90', '≥90']
    cohorts = [f'{length};identity_{identity}' for length in lengths for identity in identities]
    save('S1C', select('05_alu/alu_length_identity_stratification.tsv',
         catalogue='external', universe='all_primary', label='Alu', cohort=cohorts), 6)

    age = select('06_l1_age/subfamily_age_manifest.tsv', family='L1').dropna(subset=['ordinal'])
    enrichment = select('06_l1_age/subfamily_arm_enrichment.tsv', family='L1',
                        universe='all_primary', context='all', spacer_set='all_spacers')
    intervals = select('06_l1_age/subfamily_enrichment_chromosome_ci.tsv',
                       family='L1', universe='all_primary')
    age = age.merge(enrichment, on=['family', 'subfamily'], validate='1:1').merge(
        intervals, on=['family', 'subfamily', 'universe'], validate='1:1')
    age = age.sort_values('ordinal')
    save('S2A', age, 15)
    contrasts = select('06_l1_age/copy_age_adjustment.tsv', family='L1')
    means = read('06_l1_age/derived_L1_copy_group_means.tsv')
    assert (abs(means.recent_mean_copy_fraction - means.older_mean_copy_fraction - means.difference) < 1e-12).all()
    checked = means.merge(contrasts, left_on='adjustment', right_on='match', validate='1:1')
    assert len(checked) == 4
    assert (abs(checked.difference - checked.difference_mean_annotated_copy_fraction) < 1e-12).all()
    save('S2B', means, 4)
    save('S2_l1_copy_adjustment_contrasts', contrasts, 4)
    save('S2C', read('06_l1_age/opportunity_age_summary.tsv'), 4)
    cumulative = '06_l1_architecture/l1_cumulative_contribution.tsv'
    contributions = read(cumulative)
    assert len(contributions) == 150
    (DATA / 'S2_l1_cumulative_contribution.tsv').write_bytes(bundle.read(cumulative))
    at_5kb = contributions.loc[contributions.max_arm_length.eq(5000)]
    coverage = age[['subfamily', 'ordinal']].merge(at_5kb, on='subfamily', validate='1:1')
    save('S2D', coverage, 15)

    coverage = json.loads(bundle.read('12_pav_broad/confidence_mask_coverage_summary.json'))
    save('S3A', pd.DataFrame([
        ('Autosomes', coverage['mean_fraction_autosomal_bases_confident'], coverage['autosomal_bp']),
        ('Within IR arms', coverage['mean_fraction_ir_arm_bases_confident'], coverage['ir_arm_union_bp']),
        ('Outside IR arms', coverage['mean_fraction_non_ir_arm_bases_confident'],
         coverage['autosomal_bp'] - coverage['ir_arm_union_bp']),
    ], columns=['region', 'mean_confident_fraction', 'bases']).assign(individuals=coverage['individuals']), 3)
    save('S3B', select('12_pav_broad/confidence_stratum_summary.tsv', group_axis='confidence_status',
                       group=['both_confident', 'one_confident', 'neither_confident']), 3)
    save('S3C', select('12_pav_positional/germline_locus_edge_robustness.tsv',
                       analysis='median_normalized_offset',
                       unit=['individual_record', 'approximate_allele_equal_weight'],
                       subset=['all_paired', 'both_cuts_gt10bp_from_arm_edges']), 4)

    strict = select('12_pav_strict/breakpoint_categories.tsv', metric='same_ir_paired_arm_breakpoint').squeeze()
    broad = select('12_pav_broad/inversion_genomewide_enrichment.tsv', scope='genome',
                   size_bin='all_ge_50bp', metric='same_ir_paired_arm').squeeze()
    sniffles = select('12_sniffles/enrichment_genomewide.tsv', null_mode='nowrap',
                      scope='equal_individual_mean', size_bin='all_ge_50bp',
                      metric='same_ir_paired_arm').squeeze()
    other = select('14_clinvar/other_cohorts/inversion_enrichment_by_dataset.tsv',
                   stratum='genomewide', sv_type='inversion', endpoint='same_ir_opposite_arms',
                   cohort=['GA4K_merged', 'Jung2025_simple']).set_index('cohort')
    assert other.index.is_unique
    callsets = [
        ('HPRC PAV confident', strict.observed_total_count, strict.observed_value, strict.null_mean,
         strict.observed_to_expected_ratio, 'individual mean', 'confidence-restricted linked shifts'),
        ('HPRC PAV all PASS', broad.pooled_denominator, broad.observed_value, broad.null_mean,
         broad.observed_over_null_mean, 'individual mean', 'whole-autosome linked placements'),
        ('HPRC Sniffles2', sniffles.n_calls, sniffles.observed_fraction, sniffles.null_mean,
         sniffles.enrichment_ratio, 'individual mean', 'non-wrapping links'),
    ]
    for name, label in [('GA4K_merged', 'GA4K merged'), ('Jung2025_simple', 'Jung simple')]:
        row = other.loc[name]
        callsets.append((label, row.n_events, row.observed_fraction, row.null_mean_fraction,
                         row.fold_enrichment, 'record frequency', 'linked shifts'))
    callsets = pd.DataFrame(callsets, columns=['cohort', 'n_records', 'observed_fraction',
                            'expected_fraction', 'fold', 'aggregation', 'null'])
    assert (abs(callsets.observed_fraction / callsets.expected_fraction - callsets.fold) < 1e-8).all()
    save('S3D-E', callsets, 5)

    genes = select('08_gene_age/gene_age_ir_enrichment.tsv', cohort='protein_coding')
    save('S4A', genes.sort_values('ordered_age_index'), 6)
    save('S4B', select('08_gene_age/gene_length_by_age.tsv', cohort='protein_coding'), 6)
    age_terms = genes.loc[genes.broad_age_class.ne('ancient'), 'broad_age_class'].tolist()
    save('S4_gene_age_adjusted_odds',
         select('08_gene_age/gene_age_regression.tsv', cohort='protein_coding',
                threshold='has_ir_overlap', model='categorical_age_length_adjusted', term=age_terms), 5)
    save('S4C', select('14_phylop/paired_results.tsv', context='same_gene', mode='common_sites',
                       threshold=.5, locus_set='common_eligible_loci',
                       track=['primate17', 'mammal241', 'vertebrate100']), 3)
    chromosomes = read('13_primate_catalogue/chromosome_arm_coverage.tsv')
    assert len(chromosomes.groupby(['species', 'chromosome'])) == len(chromosomes)
    save('S5A', chromosomes, 175)
    genome = read('13_primate_catalogue/genome_summary.tsv')
    assert genome.species.is_unique
    assert (abs(genome.arm_union_bp / genome.genome_bp * 100 - genome.arm_coverage_percent) < 1e-10).all()
    save('S5A_genome_totals', genome, 7)
    for panel, metric in [('S5B', 'mean_arm_bp'), ('S5C', 'spacer_bp')]:
        save(panel, select('13_primate_catalogue/primate_distribution_histograms.tsv', metric=metric))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dossier_zip', type=Path)
    parser.add_argument('--output', type=Path, default=DATA)
    args = parser.parse_args()
    DATA = args.output.resolve()
    DATA.mkdir(parents=True, exist_ok=True)
    with ZipFile(args.dossier_zip) as archive:
        prepare(archive)
