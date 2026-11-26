"""Native GENCODE gene spans, per-gene all-isoform exon union and transcript introns."""
from pathlib import Path
import collections, gzip, pickle, re, json
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,CHROMS,GTF,require_batch
def merge(xs):
    result=[]
    for s,e in sorted(set(xs)):
        if result and s<=result[-1][1]:result[-1]=(result[-1][0],max(e,result[-1][1]))
        else:result.append((s,e))
    return result
def main():
    require_batch()
    genes={};exons=collections.defaultdict(list);tx=collections.defaultdict(list);tx_gene={}
    with (gzip.open(GTF,'rt') if GTF.suffix=='.gz' else GTF.open()) as f:
        for line in f:
            if line.startswith('#'):continue
            v=line.rstrip().split('\t')
            if v[0] not in CHROMS or v[2] not in ('gene','exon'):continue
            a=dict(re.findall(r'(\w+) "([^"]*)";',v[8]));g=a['gene_id'];s,e=int(v[3])-1,int(v[4])
            if v[2]=='gene':genes[g]=dict(chrom=v[0],start=s,end=e,gene_id=g,gene_name=a.get('gene_name',g),gene_type=a.get('gene_type','NA'),strand=v[6])
            else:
                exons[g].append((s,e));t=a['transcript_id'];tx[t].append((s,e));tx_gene[t]=g
    introns=collections.defaultdict(lambda:collections.defaultdict(list))
    for t,xs in tx.items():
        xs=merge(xs)
        for (_,e),(s,_) in zip(xs,xs[1:]):
            if s>e:introns[tx_gene[t]][(e,s)].append(t)
    annotation={g:dict(**a,exons=merge(exons[g]),introns=[(s,e,';'.join(sorted(ts))) for (s,e),ts in sorted(introns[g].items())]) for g,a in genes.items()}
    with (EXP/'annotation.pkl').open('wb') as f:pickle.dump(annotation,f)
    fields=['chrom','start','end','gene_id','gene_name','gene_type','strand']
    with (OUT/'data/genes.tsv').open('w') as f:
        f.write('\t'.join(fields)+'\n')
        for g in sorted(genes,key=lambda g:(CHROMS.index(genes[g]['chrom']),genes[g]['start'],g)):
            f.write('\t'.join(str(genes[g][k]) for k in fields)+'\n')
    (OUT/'metadata/annotation.json').write_text(json.dumps(dict(annotation=str(GTF),assembly='GRCh38',nuclear_genes=len(genes),transcripts_with_exons=len(tx),gene_biotypes='all',coordinates='BED0 half-open',intron_derivation='gaps between consecutive merged exons within each annotated transcript; not gene body minus the global exon union',same_intron_definition='entire IR span inside at least one intron of one annotated transcript of a containing gene',strict_nonexonic_definition='entire IR span has zero overlap with union of every annotated exon for that same gene'),indent=2)+'\n')
    print(len(genes),'nuclear genes;',len(tx),'transcripts',flush=True)
if __name__=='__main__':main()
