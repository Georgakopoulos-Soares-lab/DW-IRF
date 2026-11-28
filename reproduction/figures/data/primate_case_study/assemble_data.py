#!/usr/bin/env python3
"""Package five completed case studies; preserve original experiment inputs."""
from __future__ import annotations

import csv
import hashlib
import json
import os
import tarfile
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = Path(os.environ.get('DWIRF_CASE_SOURCE', ROOT / 'experiments/primate_sv_case_study_both_20261010')).resolve()
HPRC = Path(os.environ.get('DWIRF_HPRC_INVERSION_RESULTS',
                           ROOT / 'experiments/hprc_r2_pav_inversion_ir_broad_20261010/results')).resolve()
OUT = Path(os.environ.get('DWIRF_CASE_OUTPUT', HERE)).resolve()
DATA = OUT / 'data'
IDS = ['C022', 'C034', 'C187', 'C173', 'C004']
SPECIES = ['chimpanzee', 'bonobo', 'gorilla', 'sumatran_orangutan',
           'bornean_orangutan', 'siamang']
manifest = []


def read(path):
    with path.open() as f:
        reader = csv.DictReader(f, delimiter='\t')
        rows = list(reader)
        fields = reader.fieldnames
    manifest.append(dict(source=os.path.relpath(path, ROOT),
                         sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                         source_rows=len(rows)))
    return rows, fields


def write(name, rows, fields=None):
    path = DATA / name
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def filter_table(source, name, key='candidate_id', values=IDS, aliases=None):
    rows, fields = read(source)
    rows = [r for r in rows if r[key] in values]
    if aliases:
        rows = [dict(candidate_id=aliases[r[key]], **r) for r in rows]
        fields = ['candidate_id'] + fields
    write(name, rows, fields)
    return rows


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    top = filter_table(SOURCE/'top_candidates.tsv', 'top_candidates.tsv')
    human = {r['candidate_id']:r for r in top}
    assert list(human) == IDS
    aliases = {r['ir_id']:r['candidate_id'] for r in top}
    filter_table(HERE.parent/'primate_comparison/data/catalogue_manifest.tsv',
                 'catalogue_manifest.tsv',key='species',values=SPECIES)
    filter_table(HERE.parent/'primate_comparison/data/genome_summary.tsv',
                 'assembly_context.tsv',key='species',values=['human']+SPECIES)
    filter_table(SOURCE/'rankings_both.tsv', 'rankings_both.tsv')
    cross = filter_table(SOURCE/'cross_species_architecture.tsv', 'cross_species_architecture.tsv')
    filter_table(SOURCE/'candidate_selection.tsv', 'candidate_selection.tsv')
    filter_table(SOURCE/'human_extended_queries.tsv', 'human_extended_queries.tsv')
    filter_table(SOURCE/'tcga_paired_bnd_support.tsv', 'tcga_paired_bnd_support.tsv',
                 key='ir_id', values=aliases, aliases=aliases)
    combined = {}
    for stem in ['orthology_windows', 'candidate_ir_calls', 'locus_arm_hits',
                 'sequence_quality', 'sequence_validation', 'homologous_pair_validation']:
        output = []
        fields = None
        for species in SPECIES:
            names = [SOURCE/f'{species}.{stem}.tsv']
            if stem in ['sequence_quality', 'sequence_validation']:
                extra = SOURCE/f'{species}.extra.{stem}.tsv'
                if extra.exists():
                    names.append(extra)
            for path in names:
                rows, header = read(path)
                if fields is None:
                    fields = header
                assert fields == header
                output.extend(r for r in rows if r['candidate_id'] in IDS)
        write(stem+'.tsv', output, fields)
        combined[stem] = output

    pair_key = {(r['chrom'], r['raw_call_id']):r['candidate_id'] for r in top}
    mapping, fields = read(HPRC/'inversion_ir_mapping_with_confidence.tsv')
    mapping = [dict(candidate_id=pair_key[r['chrom'],r['ir_raw_call_id']], **r)
               for r in mapping if (r['chrom'],r['ir_raw_call_id']) in pair_key]
    write('hprc_inversion_ir_mapping.tsv', mapping, ['candidate_id']+fields)
    event_ids = {r['event_id'] for r in mapping}
    events, fields = read(HPRC/'inversions_with_ir_and_confidence.tsv')
    events = [r for r in events if r['event_id'] in event_ids]
    write('hprc_inversions.tsv', events, fields)
    cuts = defaultdict(list)
    for r in mapping:
        cuts[r['candidate_id'],r['left_breakpoint'],r['right_breakpoint']].append(r)
    cutrows = []
    for (cid,left,right), rows in sorted(cuts.items()):
        r = rows[0]
        cutrows.append(dict(candidate_id=cid, left_breakpoint_0based_cut=left,
                           right_breakpoint_0based_cut=right, u_left=r['u_left'],
                           u_right_reversed=r['u_right_reversed'], d_homology=r['d_homology'],
                           n_records=len(rows), n_individuals=len({x['sample_id'] for x in rows}),
                           n_both_confident_records=sum(x['confidence_status']=='both_confident' for x in rows),
                           left_outer_edge_distance_bp=int(left)-int(human[cid]['left_start_0based']),
                           right_outer_edge_distance_bp=int(human[cid]['right_end_0based'])-int(right)))
    write('hprc_reported_cut_pairs.tsv', cutrows)

    # Explicit plotting geometry: catalogue arms, validated pairs, or a detected
    # human-arm-like block. A missing equivalent IR is never drawn as absence.
    windows = {(r['candidate_id'],r['species']):r for r in combined['orthology_windows']}
    best = {(r['candidate_id'],r['species']):r for r in combined['candidate_ir_calls']
            if r['rank_within_window']=='1'}
    plotrows = []
    for cid in IDS:
        for species in ['human']+SPECIES:
            r = human[cid]
            blocks, identity, metric = [], '', ''
            status, chrom, note = 'reference', r['chrom'], 'Catalogue IR'
            if species == 'human':
                l,g,t = [int(r[k]) for k in ['arm_len_left','spacer_len','arm_len_right']]
                blocks = [(0,l,'+'),(l+g,l+g+t,'-')]
                identity, metric = r['identity_pct'], 'IRF'
            else:
                w = windows[cid,species]
                status, chrom = w['orthology_status'],w['chrom']
                r = best.get((cid,species))
                pairs = [p for p in combined['homologous_pair_validation']
                         if p['candidate_id']==cid and p['species']==species and p['validation_status']=='validated']
                hits = [h for h in combined['locus_arm_hits']
                        if h['candidate_id']==cid and h['species']==species and h['query']==cid+'_L']
                if cid=='C022' and pairs:
                    coords = {(int(p[f'block{i}_start']),int(p[f'block{i}_end'])) for p in pairs for i in [1,2]}
                    lo,hi = min(s for s,e in coords),max(e for s,e in coords)
                    for s,e in coords:
                        h = next(h for h in hits if int(h['ts'])==s and int(h['te'])==e)
                        if w['locus_strand']=='+':
                            blocks.append((s-lo,e-lo,h['strand']))
                        else:
                            blocks.append((hi-e,hi-s,'-' if h['strand']=='+' else '+'))
                    vals = [float(p['identity_pct']) for p in pairs]
                    identity = f'{min(vals):.2f}–{max(vals):.2f}' if len(vals)>1 else f'{vals[0]:.2f}'
                    metric, note = 'pair','Validated homologous blocks'
                elif r and r['arm_supported']=='True':
                    l,g,t = [int(r[k]) for k in ['arm_len_left','spacer_len','arm_len_right']]
                    blocks = [(0,l,'+'),(l+g,l+g+t,'-')]
                    identity,metric,note = r['identity_pct'],'IRF','Catalogue IR; arm-homology supported'
                elif hits and cid!='C022':
                    hits = [h for h in hits if float(h['qfrac'])>=.6]
                    if hits:
                        h = max(hits,key=lambda h:int(h['matches']))
                        strand = h['strand']
                        if w['locus_strand']=='-': strand = '-' if strand=='+' else '+'
                        blocks = [(0,int(h['te'])-int(h['ts']),strand)]
                        identity,metric = str(100*float(h['identity'])),'H:block'
                        note = f"One detected block; human-arm coverage {float(h['qfrac']):.0%}"
                if not blocks:
                    note = 'Paired architecture unresolved' if cid=='C022' else 'Copy architecture unresolved'
            blocks.sort()
            plotrows.append(dict(candidate_id=cid,species=species,orthology_status=status,
                                 chrom=chrom,blocks_relative_bp_json=json.dumps(blocks),
                                 identity_pct=identity,identity_metric=metric,display_note=note))
    write('architecture_plot_rows.tsv',plotrows)

    archive = SOURCE/'homologous_block_sequence_evidence.tar.gz'
    manifest.append(dict(source=os.path.relpath(archive, ROOT),
                         sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),source_rows='archive'))
    sequence_hashes = set()
    with tarfile.open(archive) as t:
        for member in t.getmembers():
            parts = Path(member.name).parts
            if not member.isfile() or len(parts)!=3 or parts[2].split('.')[0] not in IDS:
                continue
            assert parts[0]=='sequence_evidence' and parts[1] in SPECIES
            payload = t.extractfile(member).read()
            out = DATA/Path(member.name)
            out.parent.mkdir(parents=True,exist_ok=True)
            out.write_bytes(payload)
            if out.suffix=='.fa':
                sequence = ''.join(payload.decode().splitlines()[1:])
                sequence_hashes.add(hashlib.sha256(sequence.encode()).hexdigest())
    expected_hashes = {r[k] for r in combined['homologous_pair_validation']
                       for k in ['block1_sha256','block2_sha256']}
    assert sequence_hashes == expected_hashes
    for cid in IDS:
        rows = [r for r in mapping if r['candidate_id']==cid]
        assert len(rows)==int(human[cid]['n_sample_events'])
        assert len({r['sample_id'] for r in rows})==int(human[cid]['n_samples'])
        assert len({r['sample_id'] for r in rows if r['confidence_status']=='both_confident'})==int(human[cid]['n_confident_samples'])
        assert sum(r['candidate_id']==cid for r in cutrows)==int(human[cid]['n_distinct_exact_cut_pairs'])
    assert len(cross)==30 and len(plotrows)==35 and len(events)==len(event_ids)
    write('source_manifest.tsv',manifest)
    audit = dict(candidate_ids=IDS,n_candidates=5,nonhuman_windows=len(cross),
                 plot_rows=len(plotrows),hprc_mapping_rows=len(mapping),hprc_records=len(events),
                 exact_cut_representations=len(cutrows),
                 pair_validations=len(combined['homologous_pair_validation']),
                 extracted_sequence_hashes_verified=True,
                 human_support_counts_reproduced=True,source_experiments_preserved=True,
                 selected_from='Top five of the completed broader-discovery case-study ranking',
                 build_date='2026-10-13')
    (DATA/'validation.json').write_text(json.dumps(audit,indent=2)+'\n')
    (DATA/'provenance.json').write_text(json.dumps(dict(
        root=str(ROOT),source_experiment=str(SOURCE),hprc_results=str(HPRC),
        coordinate_convention='0-based half-open arms/blocks; human PAV endpoints are 0-based cuts',
        metrics='Catalogue identity, pair-alignment identity, and human-to-block identity are distinct; labeled in plotting inputs.',
        no_new_irf_or_annotations=True),indent=2)+'\n')

    lines = ['# Top five primate IR case studies','',
             'Paper-facing subset of the completed broad/strict HPRC case-study analysis. '
             'Original experiment data are preserved. No IRF or annotation rebuild was run.','',
             '| ID | Human IR ID | Human span (hs1, 1-based inclusive) | L/R arms; spacer (kb) | Identity | Carriers broad/strict | Context |',
             '| --- | --- | --- | --- | --- | --- | --- |']
    for r in top:
        lines.append(f"| {r['candidate_id']} | {r['ir_id']} | {r['chrom']}:{int(r['left_start_0based'])+1:,}–{int(r['right_end_0based']):,} | "
                     f"{int(r['arm_len_left'])/1000:.2f}/{int(r['arm_len_right'])/1000:.2f}; {int(r['spacer_len'])/1000:.3f} | "
                     f"{float(r['identity_pct']):.2f}% | {r['n_samples']}/{r['n_confident_samples']} | {r['notable_genes_context']} |")
    for r in top:
        lines.extend(['',f"## {r['candidate_id']}",'',r['observed_architecture'],'',r['evolutionary_hypothesis'],'',r['case_study_assessment'],'',
                      '| Species | Architecture / orthology summary |','| --- | --- |'])
        lines.extend(f"| {s.replace('_',' ').capitalize()} | {r[s]} |" for s in SPECIES)
    lines.extend(['','## Interpretation and figures','',
                  'Each PNG/PDF combines a cladogram, observed architecture, and human reported PAV cuts. '
                  'C022 uses sequence-validated nonhuman homologous blocks; C034 uses catalogue IR arms. '
                  'For C187/C173/C004, supported catalogue IRs and individual human-arm-like alignments are distinguished. '
                  'One detected block and missing catalogue calls are not claims of complete biological absence. '
                  'Single-block identity is human-to-block identity, not within-repeat identity. '
                  'Moderate flank orthology is marked M; unmarked nonhuman rows have strong flank support. '
                  'Gaps >100 kb are compressed and labeled. All comparison rows are aligned at their leftmost displayed block; '
                  'they do not imply matching genome coordinates.','',
                  'Human carrier counts are distinct individuals, not allele frequencies or recurrent mutation origins. '
                  'Exact cut pairs are coordinate representations. PAV boundaries do not resolve junction sequences. '
                  'C034 boundaries cluster 2–8/7–9 bp inside outer arm edges, so its panel plots these distances. '
                  'TCGA BND counts are generic paired-breakpoint support, not inversion/CNV classification. '
                  'Ancestral gain/loss/orientation hypotheses remain distinct from observed architecture.','',
                  '## Regenerate','',
                  '```bash',
                  'python reproduction/figures/data/primate_case_study/assemble_data.py',
                  'python reproduction/figures/data/plotter.py primate_case_study',
                  '```','',
                  'Plotting reads only adjacent `data/` inputs and shared `reproduction/figures/data/plot_common.py`. '
                  'Reassembly requires the original completed local experiment directories. '
                  'Figures are editable PDFs and 300-DPI PNGs. `data/source_manifest.tsv` fingerprints source files; '
                  '`data/validation.json` reconciles packaged carrier and event counts.'])
    summary = '\n'.join(lines)+'\n'
    (OUT/'summary.md').write_text(summary)
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    main()
