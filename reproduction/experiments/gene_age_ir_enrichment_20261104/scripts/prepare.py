"""Freeze age classes, parse existing RefSeq genes, and audit identifiers."""
import sys
sys.dont_write_bytecode=True
from settings import *
import gzip,json,re,hashlib,platform,importlib.metadata
from collections import defaultdict
from datetime import datetime,timezone
from urllib.parse import unquote
import numpy as np
import pandas as pd

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4*1024**2),b''):h.update(block)
    return h.hexdigest()
def attrs(text):return {k:unquote(v) for k,v in (piece.split('=',1) for piece in text.split(';') if '=' in piece)}
def freeze(age):
    # Source taxonomic labels follow the paper's 19-stratum scheme. Holozoa
    # predates Metazoa and is grouped with the pre-animal eukaryote classes.
    names={1:'All living / cellular organisms',2:'Eukaryota',3:'Opisthokonta',4:'Holozoa',5:'Metazoa',6:'Eumetazoa',7:'Bilateria',8:'Deuterostomia',9:'Chordata',10:'Olfactores',11:'Craniata',12:'Euteleostomi',13:'Tetrapoda',14:'Amniota',15:'Mammalia',15.1:'Mammalia: monotremes',15.2:'Mammalia: marsupials',16:'Eutheria',17:'Boreoeutheria',18:'Euarchontoglires',19:'Primates',19.1:'Primates: monkeys',19.2:'Primates: great apes'}
    rows=[]
    for label in sorted(age.loc[age.source_age_rank.notna(),'source_age_label'].unique(),key=float):
        rank=float(label);group=0 if rank==1 else 1 if rank<5 else 2 if rank<11 else 3 if rank<15 else 4 if rank<19 else 5
        rows.append(dict(source_age_label=str(label),source_age_rank=rank,source_clade=names[rank],broad_age_class=CLASSES[group],ordered_age_index=group,notes='Earliest-source stratum; broad classes fixed before IR overlap. Primate sub-strata retained in detailed data.' if group==5 else 'Pre-animal Holozoa remains eukaryote-specific.' if rank==4 else 'Six equally spaced broad ordinal steps, 0 oldest to 5 youngest; not elapsed evolutionary time.'))
    path=EXP/'data/age_class_mapping.tsv';frame=pd.DataFrame(rows)
    if path.exists():assert path.read_text()==frame.to_csv(sep='\t',index=False),'Do not alter frozen age bins'
    else:frame.to_csv(path,sep='\t',index=False)
    marker=EXP/'metadata/age_mapping_freeze.json'
    if not marker.exists():marker.write_text(json.dumps(dict(frozen_utc=datetime.now(timezone.utc).isoformat(),sha256=sha(path),IR_enrichment_values_examined=False,source_original_fine_strata_preserved=True,ordinal_index='broad bins 0,1,2,3,4,5; lower=older; primary coefficient per broad class step',boundaries='1 ancient; 2–4 pre-animal eukaryotes; 5–10 metazoans before Craniata; 11–14 vertebrates before Mammalia; 15–18 mammals before Primates; 19 and sub-strata primates'),indent=2)+'\n')
    return frame

def genes():
    sizes={c:int(n) for c,n in (x.split() for x in SIZES.read_text().splitlines()) if c in CHROMS};chrommap={};records=[]
    with gzip.open(GFF,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            t=line.rstrip('\n').split('\t')
            if len(t)!=9 or t[2] not in ['region','gene','pseudogene']:continue
            a=attrs(t[8])
            if t[2]=='region' and a.get('genome')=='chromosome':
                c='chr'+a.get('chromosome','').removeprefix('chr');chrommap[t[0]]=c
                if c in sizes:assert int(t[4])==sizes[c]
                continue
            if t[2] not in ['gene','pseudogene']:continue
            c=chrommap.get(t[0]);xref=a.get('Dbxref','');gid=re.search(r'(?:^|,)GeneID:(\d+)(?:,|$)',xref);hgnc=re.search(r'HGNC:(?:HGNC:)?(\d+)',xref)
            records.append(dict(annotation_gene_id=a.get('ID',''),gene_id=gid.group(1) if gid else '',gene_symbol=a.get('gene',a.get('Name','')),hgnc_id='HGNC:'+hgnc.group(1) if hgnc else '',chrom=c if c else t[0],start_0based=int(t[3])-1,end_0based=int(t[4]),strand=t[6],gene_biotype=a.get('gene_biotype','unknown'),feature_type=t[2],in_analysis_chromosomes=c in sizes,annotation_crossreferences=xref))
    g=pd.DataFrame(records).drop_duplicates(subset=['gene_id','chrom','start_0based','end_0based','strand','gene_biotype'])
    g['gene_length_bp']=g.end_0based-g.start_0based;assert g.gene_length_bp.gt(0).all()
    g.to_csv(EXP/'data/refseq_gene_annotation.tsv.gz',sep='\t',index=False,compression='gzip')
    return g,sizes

def main():
    age=pd.read_csv(EXP/'data/gene_age_source.tsv',sep='\t',dtype={'source_age_label':str,'source_chromosome':str},keep_default_na=False)
    age['source_age_rank']=pd.to_numeric(age.source_age_rank,errors='coerce');mapping=freeze(age)
    age=age.merge(mapping,on=['source_age_label','source_age_rank'],how='left',validate='many_to_one')
    g,sizes=genes();valid=g[g.in_analysis_chromosomes].copy()
    by_id={key:part for key,part in valid[valid.gene_id!=''].groupby('gene_id')};all_gene_ids=set(g.gene_id)
    by_hgnc={key:part for key,part in valid[valid.hgnc_id!=''].groupby('hgnc_id')}
    by_symbol={key:part for key,part in valid.groupby(valid.gene_symbol.str.upper())}
    hgnc=pd.read_csv(EXP/'data/hgnc_complete_set.txt',sep='\t',dtype=str,keep_default_na=False);hgnc=hgnc[hgnc.status=='Approved'].copy()
    indices={field:defaultdict(set) for field in ['symbol','prev_symbol','alias_symbol']}
    for idx,r in hgnc.iterrows():
        for field in indices:
            for symbol in r[field].split('|'):
                if symbol:indices[field][symbol.upper()].add(idx)
    audit=[];mapped=[]
    for a in age.to_dict('records'):
        symbol=a['source_gene_symbol'];record=dict(a,status='',mapping_method='',candidate_HGNC_records=0,candidate_gene_loci=0,gene_id='',gene_symbol='',gene_biotype='',annotation_gene_id='',mapped_hgnc_id='',entrez_from_HGNC='',ensembl_from_HGNC='',symbol_duplicate_in_RefSeq=len(by_symbol.get(symbol.upper(),[])))
        if not np.isfinite(a['source_age_rank']):record['status']='missing_source_age';audit.append(record);continue
        ids=set();field=''
        for field in ['symbol','prev_symbol','alias_symbol']:
            ids=indices[field].get(symbol.upper(),set())
            if ids:break
        record['candidate_HGNC_records']=len(ids);part=None
        if len(ids)>1:record['status']='ambiguous_HGNC_symbol';audit.append(record);continue
        if len(ids)==1:
            hr=hgnc.loc[next(iter(ids))];record.update(mapped_hgnc_id=hr.hgnc_id,entrez_from_HGNC=hr.entrez_id,ensembl_from_HGNC=hr.ensembl_gene_id)
            if hr.entrez_id in by_id:part=by_id[hr.entrez_id];record['mapping_method']='HGNC_'+field+'_to_NCBI_Gene'
            elif hr.hgnc_id in by_hgnc:part=by_hgnc[hr.hgnc_id];record['mapping_method']='HGNC_'+field+'_to_RefSeq_HGNC_xref'
            elif hr.entrez_id:
                record['status']='outside_analysis_chromosomes' if hr.entrez_id in all_gene_ids else 'stable_identifier_not_in_analysis_annotation';audit.append(record);continue
        if part is None:
            part=by_symbol.get(symbol.upper());record['mapping_method']='RefSeq_symbol_fallback'
        if part is None or not len(part):record['status']='unmapped_symbol';audit.append(record);continue
        record['candidate_gene_loci']=len(part)
        if len(part)!=1:record['status']='one_to_many_annotation_loci';audit.append(record);continue
        gene=part.iloc[0].to_dict()
        record.update({k:gene[k] for k in ['gene_id','gene_symbol','gene_biotype','annotation_gene_id']})
        record['status']='mapped_unique';audit.append(record)
        mapped.append(dict(a,**gene,mapping_method=record['mapping_method'],mapped_hgnc_id=record['mapped_hgnc_id']))
    audit=pd.DataFrame(audit);m=pd.DataFrame(mapped)
    # Multiple old source symbols mapping to one target gene are not counted
    # as separate genes. Reject conflicting ages; retain equivalent aliases.
    conflicts=set(m.groupby('annotation_gene_id').source_age_rank.nunique().loc[lambda x:x>1].index)
    audit.loc[audit.annotation_gene_id.isin(conflicts),'status']='conflicting_ages_for_target_gene'
    m=m[~m.annotation_gene_id.isin(conflicts)].copy()
    alias_counts=m.groupby('annotation_gene_id').source_gene_symbol.nunique()
    m=m.sort_values(['annotation_gene_id','source_row']).drop_duplicates('annotation_gene_id')
    m['n_equivalent_source_symbols']=m.annotation_gene_id.map(alias_counts)
    m['is_protein_coding']=m.gene_biotype=='protein_coding'
    audit['mapped_eligible']=audit.status=='mapped_unique'
    audit['retained_representative_source_row']=audit.source_row.isin(m.source_row)
    audit.to_csv(EXP/'results/mapping_audit.tsv',sep='\t',index=False,na_rep='NA')
    m.to_csv(EXP/'data/mapped_gene_age.tsv',sep='\t',index=False,na_rep='NA')
    by_age=[]
    for label in CLASSES:
        a=audit[audit.broad_age_class==label];x=m[m.broad_age_class==label]
        by_age.append(dict(broad_age_class=label,source_assigned_genes=len(a),source_rows_mapped_unique=int(a.mapped_eligible.sum()),unique_target_genes=len(x),protein_coding_target_genes=int(x.is_protein_coding.sum()),mapping_rate=float(a.mapped_eligible.mean()) if len(a) else None,unmapped_or_excluded=int((~a.mapped_eligible).sum()),ambiguous_HGNC=int((a.status=='ambiguous_HGNC_symbol').sum()),one_to_many_loci=int((a.status=='one_to_many_annotation_loci').sum())))
    pd.DataFrame(by_age).to_csv(EXP/'results/mapping_summary_by_age.tsv',sep='\t',index=False,na_rep='NA')
    sources=[dict(kind='gene_age_archive',path=EXP/'data/stein_hoshen_2021_supplement.zip',url='https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs12864-021-08066-3/MediaObjects/12864_2021_8066_MOESM1_ESM.zip',citation='Stein & Hoshen 2021, BMC Genomics 22:794; author-distributed Litman–Stein consensus ages',version='2021-11-04 supplement'),dict(kind='gene_age_workbook',path=EXP/'data/gene_age_source_stein_hoshen_2021.xlsx',url='archive member TABLE S2_HUMAN full PIVOT.xlsx',citation='Same single gene-age resource; FULL DATA with pivot, columns A:C',version='publisher supplementary workbook, source modal labels retained'),dict(kind='identifier_bridge',path=EXP/'data/hgnc_complete_set.txt',url='https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt',citation='HGNC approved symbol/previous symbol/alias to NCBI Gene and HGNC identifiers',version='Last-Modified 2026-10-30'),dict(kind='gene_annotation',path=GFF,url='existing project file',citation='RefSeq GCF_009914755.1 T2T-CHM13v2.0 genomic GFF',version='existing project annotation, read-only'),dict(kind='IR_arm_mask',path=IR_BED,url='existing project file',citation='Production CHM13 long-IR merged arm mask from September genic enrichment; no spacers; retained source calls arms>=1kb',version='paper_enrichment_analysis_20260909'),dict(kind='chromosome_sizes',path=SIZES,url='existing project file',citation='CHM13v2 chromosome sizes; agrees with every relevant GFF chromosome region',version='existing HPRC metadata, chr1–22 X Y')]
    for r in sources:r.update(bytes=r['path'].stat().st_size,sha256=sha(r['path']),path=str(r['path']),retrieved_utc=datetime.now(timezone.utc).isoformat())
    pd.DataFrame(sources).to_csv(EXP/'metadata/source_manifest.tsv',sep='\t',index=False)
    info=dict(total_source_rows=len(age),age_annotated_rows=int(age.source_age_rank.notna().sum()),unique_source_symbols=age.source_gene_symbol.nunique(),missing_age_rows=int(age.source_age_rank.isna().sum()),mapping_status_counts=audit.status.value_counts().to_dict(),unique_mapped_genes=len(m),protein_coding_mapped_genes=int(m.is_protein_coding.sum()),non_protein_coding_mapped_genes=int((~m.is_protein_coding).sum()),source_duplicate_symbols=int(age.source_gene_symbol.duplicated().sum()),annotation_duplicate_symbol_names=int((valid.groupby(valid.gene_symbol.str.upper()).size()>1).sum()),annotation_multiple_loci_NCBI_IDs=int((valid[valid.gene_id!=''].groupby('gene_id').size()>1).sum()),target_genes_with_equivalent_source_aliases=int((alias_counts>1).sum()),target_genes_with_conflicting_ages=len(conflicts),all_age_sensitivity='This age resource lists originally protein-coding genes only; all mapped current RefSeq biotypes is a reclassification sensitivity, not a comprehensive noncoding gene-age cohort.',source_identifiers='Author worksheet supplies HGNC symbols only. Stable-ID bridge uses current approved symbols, then previous symbols, then aliases, case-normalized; unique matches only. Primary stable-ID priority NCBI Gene, then annotated HGNC cross-reference. RefSeq symbol-only fallback only if no authoritative stable mapping is available. No age dataset mixing.',original_Claude_reproduction='Not recoverable: no gene-age data/code in repository, no hits among 1659 tabular headers; only a README task note. Published-source analysis is an independent audit, not an exact reproduction.')
    (EXP/'metadata/mapping_summary.json').write_text(json.dumps(info,indent=2)+'\n')
    params=dict(primary_cohort='Uniquely mapped current RefSeq protein_coding genes with an assigned source age',sensitivity_cohort='All uniquely mapped source age genes, regardless of current RefSeq biotype',chromosomes=CHROMS,coordinates='GFF gene-body [start-1,end); existing production merged IR arms already BED 0-based half-open. Base overlaps require positive width. No spacers, no breakpoint tolerance.',bp_primary='Within each age class and cohort, merge gene bodies per chromosome before measuring IR-arm overlap; report summed unmerged body/overlap separately.',null='1000 independent iterations; one uniform integer circular offset per chromosome shifts the entire merged IR arm mask; fixed genes and ages. Same offsets across classes/cohorts.',iterations=1000,seed=SEED,primary_empirical_P='Two-sided min(1,2*min((1+#null>=obs)/1001,(1+#null<=obs)/1001)); both one-sided tails also saved; BH across six broad ages per cohort',IR_minimum_retained_arm_bp=1000,age_classes=CLASSES,ordered_age_index='0 ancient to 5 primate, one equally spaced broad category step; exact original Claude coding unknown',binary_thresholds=['overlap_bp>=1','overlap_bp>=100','overlap_bp/gene_length>=0.01'],regression='Binomial logistic: age only; age+log10 gene length. Model-based Wald 95% CI. Categorical age + log10 length compared to ordered model by likelihood-ratio test (4 df). Gene dependence remains a caveat.',compute='Local; interval-prefix lookup on existing mask avoids per-base arrays and large IR tables',software=dict(Python=platform.python_version(),**{k:importlib.metadata.version(k) for k in ['numpy','pandas','scipy','statsmodels','matplotlib']}))
    (EXP/'metadata/parameters.json').write_text(json.dumps(params,indent=2)+'\n')
    print(json.dumps(info,indent=2),flush=True)
if __name__=='__main__':main()
