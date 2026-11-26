"""Build the biological-context cohorts before reading any phyloP scores."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import bisect, pickle, json, gzip
import pandas as pd
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,CHROMS,require_batch
def overlap(xs,s,e):
    i=bisect.bisect_left(xs,(e,))-1
    return i>=0 and xs[i][1]>s
def main():
    require_batch()
    with (EXP/'annotation.pkl').open('rb') as f:ann=pickle.load(f)
    counts=pd.concat([pd.read_csv(EXP/'representatives'/f'{c}.counts.tsv',sep='\t') for c in CHROMS],ignore_index=True)
    counts.to_csv(OUT/'data/context_counts_by_chromosome.tsv',sep='\t',index=False)
    df=pd.concat([pd.read_csv(EXP/'representatives'/f'{c}.same_gene.tsv',sep='\t') for c in CHROMS],ignore_index=True)
    records=[];assignments=[];requests=[]
    for r in df.to_dict('records'):
        gids=r['same_gene_ids'].split(';');s,e=r['left_start'],r['right_end'];same_introns=[];nonexonic=[];strict_introns=[]
        for g in gids:
            a=ann[g]
            assert a['chrom']==r['chrom'] and a['start']<=s<r['left_end']<=r['right_start']<e<=a['end']
            # Explicit spacer containment, including a possible zero-length spacer.
            assert a['start']<=r['left_end']<=r['right_start']<=a['end']
            clear=not overlap(a['exons'],s,e)
            containing=[(x,y,t) for x,y,t in a['introns'] if x<=s and e<=y]
            if clear:nonexonic.append(g)
            if containing:same_introns.append(g)
            if clear and containing:strict_introns.append(g)
            assignments.append(dict(ir_id=r['ir_id'],gene_id=g,gene_name=a['gene_name'],gene_type=a['gene_type'],gene_start=a['start'],gene_end=a['end'],strand=a['strand'],spacer_contained=True,same_intron=bool(containing),strict_nonexonic=clear,intron_evidence='|'.join(f'{x}-{y}:{t}' for x,y,t in containing)))
        # Fixed score-independent assignment for display; every valid gene assignment is retained.
        primary=min(gids,key=lambda g:(ann[g]['end']-ann[g]['start'],g))
        r.update(gene_id=primary,gene_name=ann[primary]['gene_name'],gene_type=ann[primary]['gene_type'],n_containing_genes=len(gids),spacer_containment_verified=True,same_intron=bool(same_introns),same_intron_gene_ids=';'.join(same_introns),strict_nonexonic=bool(nonexonic),strict_nonexonic_gene_ids=';'.join(nonexonic),strict_same_intron=bool(strict_introns),strict_same_intron_gene_ids=';'.join(strict_introns))
        records.append(r)
        for region,lo,hi in [('left',s,r['left_end']),('right',r['right_start'],e),('spacer',r['left_end'],r['right_start'])]:
            if hi>lo:requests.append((r['chrom'],lo,hi,r['ir_id']+'::'+region))
    result=pd.DataFrame(records)
    result.to_csv(OUT/'data/same_gene_loci.tsv.gz',sep='\t',index=False,compression='gzip')
    pd.DataFrame(assignments).to_csv(OUT/'data/gene_assignments.tsv.gz',sep='\t',index=False,compression='gzip')
    used_genes=sorted({a['gene_id'] for a in assignments})
    with gzip.open(OUT/'data/annotation_subset.json.gz','wt') as f:
        json.dump({g:ann[g] for g in used_genes},f,separators=(',',':'))
    with (EXP/'scoring_regions.bed').open('w') as f:
        for row in sorted(requests,key=lambda x:(CHROMS.index(x[0]),x[1],x[2],x[3])):f.write('\t'.join(map(str,row))+'\n')
    merged=[]
    for c in CHROMS:
        xs=sorted((r.left_start,r.right_end) for r in result[result.chrom==c].itertuples())
        for s,e in xs:
            if merged and merged[-1][0]==c and s<=merged[-1][2]:merged[-1]=(c,merged[-1][1],max(e,merged[-1][2]))
            else:merged.append((c,s,e))
    with (EXP/'merged_scoring_spans.bed').open('w') as f:
        for row in merged:f.write('\t'.join(map(str,row))+'\n')
    summary={k:int(counts[k].sum()) for k in counts.columns if k!='chrom'}
    summary.update(same_intron_irs=int(result.same_intron.sum()),strict_nonexonic_irs=int(result.strict_nonexonic.sum()),strict_same_intron_irs=int(result.strict_same_intron.sum()),unique_scoring_span_bp=sum(e-s for _,s,e in merged),merged_scoring_spans=len(merged))
    (OUT/'metadata/context_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':main()
