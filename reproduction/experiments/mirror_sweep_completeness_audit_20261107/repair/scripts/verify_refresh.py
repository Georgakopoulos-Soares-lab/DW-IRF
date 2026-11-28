"""Independent interval, summary, scope and artifact checks after the repair."""
from pathlib import Path
import csv, json, hashlib, statistics, tarfile

BASE=Path(__file__).resolve().parents[2]
ROOT=BASE.parents[1]
REPAIR=BASE/'repair'
PAPER=ROOT/'figures/data/mirror_repeats'
def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    cert=json.loads((REPAIR/'outputs/completion_certificate.json').read_text())
    assert cert['status']=='COMPLETE'
    assert sum(r['expected_D_values'] for r in cert['rows'])==1558650
    assert sum(r['successful_D_values'] for r in cert['rows'])==1558650
    assert cert['missing_D_values']==cert['failed_D_values']==0
    chroms={r['chrom']:r for r in rows(PAPER/'data/by_chrom.tsv')}
    allcalls=[];bp=0;counts=0;checks=[]
    for record in cert['rows']:
        chrom=record['chrom']
        path=REPAIR/'outputs/catalogue/mirror'/chrom/'tables/all_arm1000_contained_filtered_compact.tsv'
        calls=rows(path);assert len(calls)==record['retained_calls'] and sha(path)==record['catalogue_sha256']
        # Sweep endpoints independently rather than calling the production merge helper.
        edges={}
        for call in calls:
            for arm in ['left','right']:
                lo=int(float(call[arm+'_start']))-1;hi=int(float(call[arm+'_end']))
                assert 0<=lo<hi<=int(chroms[chrom]['chrom_size_bp'])
                edges[lo]=edges.get(lo,0)+1;edges[hi]=edges.get(hi,0)-1
        depth=0;last=0;union=0
        for position,change in sorted(edges.items()):
            if depth:union+=position-last
            depth+=change;last=position
        assert depth==0 and union==int(chroms[chrom]['arm_union_bp'])
        assert len(calls)==int(chroms[chrom]['retained_calls'])
        bp+=union;counts+=len(calls);allcalls.extend(calls)
        checks.append(dict(chrom=chrom,calls=len(calls),arm_union_bp=union,sha256=sha(path)))
    total=rows(PAPER/'data/total.tsv')[0]
    assert counts==int(total['total_retained_calls']) and bp==int(total['total_arm_union_bp'])
    geometry=rows(PAPER/'data/geometry_summary.tsv')[0]
    for field in ['mean_arm_len','spacer_len','identity']:
        values=[float(r[field]) for r in allcalls]
        for name,value in [('min',min(values)),('median',statistics.median(values)),('max',max(values))]:
            assert abs(value-float(geometry[field+'_'+name]))<1e-6
    assert len(rows(PAPER/'data/arm_vs_spacer.tsv'))==counts
    with tarfile.open(REPAIR/'outputs/per_D_evidence.tar.gz') as tf:
        metadata=[json.load(tf.extractfile(m)) for m in tf if m.name.endswith('/run_metadata.json')]
    assert len(metadata)==5 and all(int(m['exit_code'])==0 for m in metadata)
    unchanged=[]
    for original in json.loads((REPAIR/'metadata/local_before_refresh.json').read_text()):
        p=Path(original['path']);rel=str(p.relative_to(ROOT))
        if rel.startswith('figures/data/ir_coverage/') and rel not in {
            'figures/data/ir_coverage/plot.py','figures/data/ir_coverage/summary.md',
            'figures/data/ir_coverage/data/mirror_total.tsv','figures/data/ir_coverage/data/mirror_by_chrom.tsv',
            'figures/data/ir_coverage/plots/mirror_coverage.pdf','figures/data/ir_coverage/plots/mirror_coverage.png'}:
            assert sha(p)==original['sha256'],rel
            unchanged.append(rel)
    figures=[]
    for folder,names in [(PAPER/'plots',['coverage_by_chrom','coverage_total','arm_length_vs_spacer']),
                         (ROOT/'figures/data/ir_coverage/plots',['mirror_coverage'])]:
        for name in names:
            for ext in ['png','pdf']:
                p=folder/(name+'.'+ext);assert p.stat().st_size>1000
                figures.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
    output=dict(status='PASS',independent_endpoint_union_checks=checks,total_calls=counts,total_arm_union_bp=bp,
                geometry_summaries_verified=True,successful_repair_metadata=5,unrelated_ir_coverage_files_unchanged=unchanged,
                figures=figures)
    (REPAIR/'metadata/final_verification.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({k:v for k,v in output.items() if k not in ['independent_endpoint_union_checks','figures','unrelated_ir_coverage_files_unchanged']},indent=2))
if __name__=='__main__':main()
