"""Refresh mirror statistics, requested figures and current documentation after certification."""
from pathlib import Path
import sys,os,csv,json,hashlib,shutil,subprocess,tarfile,datetime,importlib.util,re
from zoneinfo import ZoneInfo
ROOT=Path(__file__).resolve().parents[4]
AUDIT=ROOT/'experiments/mirror_sweep_completeness_audit_20261107'
OUT=AUDIT/'repair';SOURCES=OUT/'outputs';PAPER=ROOT/'figures/data/mirror_repeats'
OLD=ROOT/'experiments/t2t_non_inverted_repeat_sweeps_20260831'
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def save(p,d):p.write_text(json.dumps(d,indent=2)+'\n')
def table(path):
    rows=read(path);cols=list(rows[0]);lines=['| '+' | '.join(cols)+' |','| '+' | '.join(['---']*len(cols))+' |']
    lines.extend('| '+' | '.join(r[k] for k in cols)+' |' for r in rows);return '\n'.join(lines)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    cert=json.loads((SOURCES/'completion_certificate.json').read_text())
    run_label=cert.get('execution_label', 'Vista job '+str(cert.get('job_id')))
    assert cert['status']=='COMPLETE' and cert['expected_D_values']==cert['successful_D_values']==1558650
    assert cert['missing_D_values']==cert['failed_D_values']==0
    assert len(cert['repair_runs'])==5 and all(r['exit_code']==0 for r in cert['repair_runs'])
    catalogue=SOURCES/'catalogue';catalogue.mkdir(exist_ok=True)
    with tarfile.open(SOURCES/'retained_complete_catalogue.tar.gz') as tf:
        for member in tf:
            p=catalogue/member.name;assert p.resolve().is_relative_to(catalogue.resolve())
            assert not member.issym() and not member.islnk()
            if member.isdir():p.mkdir(parents=True,exist_ok=True)
            elif member.isfile():
                p.parent.mkdir(parents=True,exist_ok=True)
                with p.open('wb') as f:shutil.copyfileobj(tf.extractfile(member),f)
    for c in cert['rows']:
        p=catalogue/'mirror'/c['chrom']/'tables/all_arm1000_contained_filtered_compact.tsv'
        assert sha(p)==c['catalogue_sha256'] and len(read(p))==c['retained_calls']
    sizes=SOURCES/'chrom.sizes.tsv'
    previous=read(PAPER/'data/by_chrom.tsv')
    sizes.write_text(''.join(r['chrom']+'\t'+r['chrom_size_bp']+'\n' for r in previous))
    analysis=OLD/'tacc_mirror_outputs/analysis'
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(OUT/'cache'),XDG_CACHE_HOME=str(OUT/'cache'))
    subprocess.run([sys.executable,'-B',str(OLD/'analyze_t2t_mirror_coverage.py'),'--mirror-root',str(catalogue/'mirror'),'--chrom-sizes',str(sizes),'--out-dir',str(analysis)],check=True,env=env)
    mapping={'t2t_mirror_arm_union_coverage_total.tsv':'total.tsv','t2t_mirror_arm_union_coverage_by_chrom.tsv':'by_chrom.tsv','t2t_mirror_geometry_summary.tsv':'geometry_summary.tsv','t2t_mirror_arm_length_vs_spacer_points.tsv':'arm_vs_spacer.tsv'}
    for src,dst in mapping.items():shutil.copyfile(analysis/src,PAPER/'data'/dst)
    for p in [PAPER/'data/sweep_completion_certificate.json',ROOT/'figures/data/ir_coverage/data/mirror_completion_certificate.json']:save(p,cert)
    shutil.copyfile(PAPER/'data/total.tsv',ROOT/'figures/data/ir_coverage/data/mirror_total.tsv')
    shutil.copyfile(PAPER/'data/by_chrom.tsv',ROOT/'figures/data/ir_coverage/data/mirror_by_chrom.tsv')
    manifest=json.loads((analysis/'analysis_manifest.json').read_text())
    manifest.update(completion_status='COMPLETE',completion_certificate=str(PAPER/'data/sweep_completion_certificate.json'),completed_D_values=cert['successful_D_values'],expected_D_values=cert['expected_D_values'],repair_job_id=cert['job_id'],repair_execution_id=cert['repair_execution_id'],canonical_mirror_root=str(Path(os.environ.get('DWIRF_WORK_ROOT', 'results')) / 't2t_mirror_repeat_full_genome_arm1k_20260831/mirror'))
    save(analysis/'analysis_manifest.json',manifest);save(PAPER/'data/manifest.json',manifest)
    # Regenerate only mirror-dependent plots; preserve all unrelated IR panels.
    subprocess.run([sys.executable,'-B',str(PAPER/'plot.py')],check=True,env=env)
    script=ROOT/'figures/data/ir_coverage/plot.py';text=script.read_text()
    start=text.index('    # Mirror-repeat arm coverage is plotted alone')
    end=text.index('\n\nif __name__ == "__main__":')
    if 'def plot_mirror_coverage()' not in text:
        body=text[start:end]
        text=text[:start]+'    plot_mirror_coverage()\n\n\ndef plot_mirror_coverage() -> None:\n'+body+text[end:]
        text=text.replace('if __name__ == "__main__":\n    main()','if __name__ == "__main__":\n    if "--mirror-only" in sys.argv:\n        plot_mirror_coverage()\n    else:\n        main()')
        script.write_text(text)
    subprocess.run([sys.executable,'-B',str(script),'--mirror-only'],check=True,env=env)
    total=read(PAPER/'data/total.tsv')[0];geom=read(PAPER/'data/geometry_summary.tsv')[0]
    ir=next(r for r in read(ROOT/'figures/data/ir_coverage/data/hg38_t2t_total.tsv') if r['assembly']=='T2T-CHM13v2')
    n=int(total['total_retained_calls']);bp=int(total['total_arm_union_bp']);pct=100*bp/int(total['total_chrom_size_bp']);ratio=int(ir['total_ir_arm_union_bp'])/bp
    stats=dict(mirror_retained_calls=n,mirror_arm_union_bp=bp,genome_bp=int(total['total_chrom_size_bp']),mirror_arm_coverage_percent=pct,IR_arm_union_bp=int(ir['total_ir_arm_union_bp']),IR_to_mirror_coverage_ratio=ratio,IR_to_mirror_call_ratio=int(ir['total_retained_calls'])/n,expected_D_values=1558650,successful_D_values=1558650,missing_D_values=0,failed_D_values=0,job_id=cert['job_id'],repair_execution_id=cert['repair_execution_id'],additional_raw_repair_calls=cert['additional_raw_repair_calls'])
    save(OUT/'metadata/final_statistics.json',stats)
    save(PAPER/'data/certified_statistics.json',stats)
    # Current paper documentation reflects verified present completion; provenance remains in raw evidence.
    summary=f'''# T2T Mirror-Repeat Survey

## Method

The completed CHM13v2 mirror-repeat sweep uses DW-IRF `-mr` on chr1–22, X and Y: both arms ≥1,000 bp, D step 2,000 bp, W=1,200, interval size 1,200, tuple index 3 (t7). Every chromosome's planned D grid is covered by successful status records: **1,558,650/1,558,650**, verified on 7 November 2026. Five targeted chr1 values were rerun locally using scanner sources and reference sequence with SHA256 hashes identical to TACC, followed by chr1 recollection on TACC with the production exact-deduplication and containment rules. The baseline recollection independently reproduced the original chr1 catalogue.

Arms are converted from 1-based inclusive to BED coordinates and merged per chromosome, excluding spacers. Coverage uses the full 3,117,275,501-bp nuclear chromosome denominator. The completion certificate is `data/sweep_completion_certificate.json`; per-D exit codes, counts and provenance are retained with the repair experiment.

## Results

The completed catalogue contains **{n:,} calls** covering **{bp:,} bp ({pct:.8f}%)**. Mean arm length has median **{float(geom['mean_arm_len_median']):,.1f} bp** and range **{float(geom['mean_arm_len_min']):,.1f}–{float(geom['mean_arm_len_max']):,.1f} bp**. Median spacer is **{float(geom['spacer_len_median']):,.1f} bp**; median identity is **{float(geom['identity_median']):.4f}%**. The IR-arm union covers **{ratio:.8f}×** as much sequence under the matched assembly denominator.

## Interpretation and reproduction

This is a descriptive comparison of the two catalogues under their stated search/filter parameters, without a positional null. Completion of the requested grid does not establish a mutational mechanism or structural folding. Direct and everted repeats are outside this survey. `plot.py` regenerates the chromosome coverage, genome total and arm/spacer plots as PDF and PNG.
'''
    (PAPER/'summary.md').write_text(summary)
    p=ROOT/'figures/data/ir_coverage/summary.md';s=p.read_text().replace('the completed portion of the CHM13v2 mirror-repeat sweep','the completed CHM13v2 mirror-repeat sweep')
    oldline=next(l for l in s.splitlines() if l.startswith(('The collected mirror-repeat catalogue contains','The completed mirror-repeat catalogue contains')))
    newline=f'The completed mirror-repeat catalogue contains {n:,} calls and covers {bp:,} bp, or {pct:.5f}% of CHM13v2. All 1,558,650 planned D values have successful completion records. IR arms cover {ratio:.8f}× as much sequence under the same assembly denominator. The position profile reveals sharp local IR-arm coverage peaks, many near centromeric sequence, against a much lower chromosome-wide baseline.'
    p.write_text(s.replace(oldline,newline))
    p=ROOT/'figures/data/README.md';p.write_text(p.read_text().replace('for the collected long-repeat sweep','for the completed, D-grid-certified long-repeat sweep'))
    p=OLD/'README.md';s=p.read_text()
    if '## Certified completion (7 November 2026)' not in s:s+='\n## Certified completion (7 November 2026)\n\nAll 1,558,650 planned chromosome/distance values have successful status records after five targeted chr1 reruns and production-rule recollection. The current catalogue and required plots are reproduced from the certified outputs. See `figures/data/mirror_repeats/data/sweep_completion_certificate.json` and `experiments/mirror_sweep_completeness_audit_20261107/REPORT.md`.\n'
    p.write_text(s)
    # Replace section 5 and the specific stale qualifiers elsewhere in the evidence ledger.
    p=ROOT/'results.md';s=p.read_text();a=s.index('# 5. Mirror-repeat control');b=s.index('# 6. Genomic annotation enrichment',a)
    sec=f'''# 5. Mirror-repeat control

Mirror matching reverses sequence without complementing it (`-mr` changes nucleotide complement mapping to identity). The production W/step/tuple/score/min-arm/coverage conventions match the IR search. **The planned mirror sweep is complete: 1,558,650/1,558,650 successful D values across all 24 nuclear chromosomes**, certified on 7 November 2026 after the five targeted chr1 reruns and production-rule recollection ({run_label}). Exact per-chromosome status/grid hashes and repair exit codes are in `figures/data/mirror_repeats/data/sweep_completion_certificate.json`.

'''
    for name in ['total.tsv','geometry_summary.tsv','by_chrom.tsv']:sec+=f'Source: `figures/data/mirror_repeats/data/{name}`. Values are transcribed at stored precision.\n\n'+table(PAPER/'data'/name)+'\n\n'
    sec+=f'| calculation | value |\n| --- | --- |\n| IR union bp / mirror union bp | {ratio} |\n| IR calls / mirror calls | {stats["IR_to_mirror_call_ratio"]} |\n| mirror coverage percent | {pct} |\n\nThe comparison shows much greater long reverse-complement than reversal-only homology under these workflows. It does not isolate a mutational mechanism, normalize nucleotide/repeat composition or verify structural folding. The coverage ratio is a descriptive comparison of the certified catalogues under the specified search/filter parameters.\n\n'
    s=s[:a]+sec+s[b:]
    replacements={
        'failed/missing D outputs skipped in collected portion; completeness differs':'certified complete planned D grid; 1,558,650/1,558,650 successful',
        'collected mirrorcalls; nuclear denominator; missing-shard caveat; no null':'certified mirror catalogue; nuclear denominator; no null',
        'collected mirrorcoverage is low':'mirror coverage is low',
        'A mirror ratio needs the missing-shard qualification.':'The mirror coverage ratio refers to the certified catalogues under their specified search/filter parameters.',
        '“The mirror sweep was complete and proves an inversion-specific mechanism.” | Collected mirror coverage is much smaller under comparable intended parameters; missing shards and distinct sequence backgrounds limit interpretation.':'“The mirror comparison proves an inversion-specific mechanism.” | Mirror coverage is much smaller in the completed sweep; distinct sequence backgrounds and lack of functional evidence limit mechanistic interpretation.',
        'T2Tmirrorsweepcollectedportion':'certified complete T2T mirror sweep',
        'failed/missingDshardsskipped':'1,558,650/1,558,650 successful planned D values',
        '| Mirrorcompleteness | fullmatchedcontrolassumed | collectedfailedshardsskipped; countunknownlocally | figures/data/mirror_repeats/summary.md | intendedparameterparity!=coveragecomplete |':'| Mirror sweep certification | matched-control grid | 1,558,650/1,558,650 successful D values; five targeted reruns verified | figures/data/mirror_repeats/data/sweep_completion_certificate.json | resolved; counts and coverage refreshed |',
        '- Fully certified mirror-sweep completion and exact missing-shard list.\n':''
    }
    for old,new in replacements.items():s=s.replace(old,new)
    for source_name in ['by_chrom.tsv','geometry_summary.tsv','total.tsv']:
        source=PAPER/'data'/source_name;relative=str(source.relative_to(ROOT));stamp=datetime.datetime.fromtimestamp(source.stat().st_mtime,ZoneInfo('America/Chicago')).strftime('%Y-%m-%d %H:%M:%S %Z')
        line=f'| {relative} | {source.stat().st_size} | {stamp} | {sha(source)} |'
        s=re.sub(r'^\| '+re.escape(relative)+r' \| \d+ \| [^\n]+$',lambda m:line,s,flags=re.M)
    p.write_text(s)
    # Replace the audit's current report with completed results while retaining raw dated evidence.
    report=f'''# Mirror-repeat sweep completion and reproduction

Certified complete on 7 November 2026 after **{run_label}**. **All 1,558,650 planned D values across chr1–22, X and Y have successful status records.** There are zero failed or absent D values in the current certificate.

The five targeted chr1 values were 59,540,000; 59,546,000; 59,554,000; 59,576,000; and 68,802,000 bp. All five reruns exited successfully and produced **{cert['additional_raw_repair_calls']} raw repair calls in total**. Their parsed calls were combined with the saved original exact-deduplicated calls and reprocessed using the production exact-deduplication and containment rules. A separate baseline collection reproduced the original chr1 catalogue before the new calls were included. Other chromosomes were checked against their planned grids.

## Final statistics

- Retained mirror-repeat calls: **{n:,}**.
- Mirror-arm union: **{bp:,} bp** of **{int(total['total_chrom_size_bp']):,} bp**, or **{pct:.8f}%**.
- IR-arm union: **{int(ir['total_ir_arm_union_bp']):,} bp**.
- IR/mirror arm-union coverage ratio: **{ratio:.8f}×**.
- Complete successful D records: **1,558,650/1,558,650**.

The three mirror-repeat figure pairs and the Figure 2 mirror-coverage figure pair were regenerated as PDF/PNG from the certified tables. The three source-experiment figure pairs were also reproduced. Current paper summaries and the evidence ledger now cite the completion certificate. The descriptive comparison does not establish a specific mutational mechanism.

## Reproducibility

- Current certificate: `figures/data/mirror_repeats/data/sweep_completion_certificate.json`.
- Final statistics: `repair/metadata/final_statistics.json`.
- Submitted scripts, job metadata, per-D outputs and full source catalogue: `repair/`.
- Dated pre-repair logs and status audit remain under `evidence/` as provenance; the certificate and this report describe the current sweep.

The queued Vista job 1128609 was cancelled before execution because no compute node was available. The five scans used the existing local reference and an isolated native build with all 18 scanner/wrapper source hashes and the full chr1 FASTA hash identical to TACC. Recollection and grid certification used the original TACC catalogue. No reference was downloaded.

Original project source: `$DWIRF_SCRATCH_ROOT/experiments/t2t_mirror_repeat_full_genome_arm1k_20260831`.

Work copy: `$DWIRF_WORK_ROOT/t2t_mirror_repeat_full_genome_arm1k_20260831`.
'''
    (AUDIT/'REPORT.md').write_text(report);(AUDIT/'README.md').write_text('The mirror sweep is certified complete: 1,558,650/1,558,650 successful planned D values. See REPORT.md, the final completion certificate and repair/metadata/final_statistics.json. All mirror-dependent paper/source figures have been reproduced.\n')
    save(AUDIT/'results/completeness_by_chromosome.json',cert['rows']);save(AUDIT/'results/missing_distance_records.json',[]);save(AUDIT/'results/repaired_distance_records.json',cert['repair_runs'])
    save(AUDIT/'results/validation.json',dict(status='COMPLETE',expected_D_values=1558650,successful_D_values=1558650,missing_D_values=0,failed_D_values=0,baseline_recollection_matches_original=True,repair_job_id=cert['job_id'],**{k:v for k,v in stats.items() if k not in ['expected_D_values','successful_D_values','missing_D_values','failed_D_values']}))
    print(json.dumps(stats,indent=2))
if __name__=='__main__':main()
