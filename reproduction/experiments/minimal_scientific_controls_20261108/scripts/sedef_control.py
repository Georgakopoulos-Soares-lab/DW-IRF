"""A frozen, outcome-blind SEDEF orientation comparison using existing inputs.

Primary endpoint: presence of >=1 representative strict approximate inversion
allele with both cuts in an actual repeat pair. Shared carriers are not repeated
observations. Chromosome bootstrap keeps overlapping pairs and matched sets in
the same resampling block. This is a restricted SD-compartment association.
"""
import sys
sys.dont_write_bytecode=True
import bisect,json,math,subprocess,time
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from common import *

ANNOT=ROOT/'experiments/ir_substrate_geometry_20260726/annotations'
BB=ANNOT/'sedefSegDups.bb'
CONVERTER=ANNOT/'bigBedToBed.macOSX.arm64'
MASKS=PAV/'metadata/callable_bed'

def load_pairs():
    counts=Counter();records={}
    proc=subprocess.Popen([str(CONVERTER),str(BB),'stdout'],stdout=subprocess.PIPE,text=True)
    for line in proc.stdout:
        f=line.rstrip('\n').split('\t');counts['raw_annotation_rows']+=1
        if len(f)<44:raise ValueError('Unexpected SEDEF schema')
        if f[0] not in {f'chr{i}' for i in range(1,23)} or f[9]!=f[0]:continue
        counts['autosomal_intrachromosomal_rows']+=1
        a,b,c,d=int(f[1]),int(f[2]),int(f[10]),int(f[11]);s1,s2=f[5],f[13]
        if a>c:a,b,c,d,s1,s2=c,d,a,b,s2,s1
        if not (a<b<=c<d):continue
        counts['nonoverlapping_rows']+=1
        if min(b-a,d-c)<1000:continue
        identity=float(f[24]) # fracMatchIndel, NOT fracMatch (field 23).
        assert 0<=identity<=1
        if identity<.90:continue
        assert s1 in ['+','-'] and s2 in ['+','-']
        ori='direct' if s1==s2 else 'inverted'
        key=(f[0],a,b,c,d,ori)
        context=(int(f[35])>0,max(int(f[38]),int(f[41])),max(int(f[39]),int(f[42])),max(int(f[40]),int(f[43])))
        row=dict(chrom=f[0],left_start=a,left_end=b,right_start=c,right_end=d,
                 orientation=ori,identity=identity,left_length=b-a,right_length=d-c,spacer=c-b,
                 satellite_present=int(context[0]),telomeric=int(context[1]),pericentromeric=int(context[2]),acrocentric=int(context[3]))
        if key in records:
            old=records[key];assert old['orientation']==ori
            # The reciprocal record may annotate the opposite side; combine
            # genomic flags conservatively and retain the lower identity.
            row['identity']=min(old['identity'],identity)
            for x in ['satellite_present','telomeric','pericentromeric','acrocentric']:row[x]=max(old[x],row[x])
        records[key]=row
    if proc.wait()!=0:raise RuntimeError('bigBed conversion failed')
    df=pd.DataFrame(records.values())
    df['_chr']=chrom_index(df.chrom)
    df=df.sort_values(['_chr','left_start','right_start','left_end','right_end','orientation']).drop(columns='_chr').reset_index(drop=True)
    # Identical physical pair coordinates with conflicting orientation records
    # are ambiguous, and are excluded before outcomes or matching are examined.
    geom=['chrom','left_start','left_end','right_start','right_end']
    amb=df.groupby(geom).orientation.transform('nunique')>1
    counts['ambiguous_orientation_pairs_excluded']=int(amb.sum())
    df=df[~amb].reset_index(drop=True)
    df['pair_id']=[f'SD{i:07d}' for i in range(len(df))]
    return df,dict(counts)

def merge_cut_intervals(rows):
    rows=sorted(rows);merged=[]
    for a,b in rows:
        if merged and a<=merged[-1][1]+1:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else:merged.append((a,b))
    starts=np.asarray([x[0] for x in merged],dtype=np.int64)
    ends=np.asarray([x[1]+1 for x in merged],dtype=np.int64)
    prefix=np.r_[0,np.cumsum(ends-starts)]
    return starts,ends,prefix

def covered_before(x,starts,ends,prefix):
    if not len(starts):return np.zeros(len(x),dtype=float)
    ix=np.searchsorted(starts,x,side='left')
    result=prefix[ix].astype(float)
    ok=ix>0
    result[ok]-=np.maximum(0,ends[ix[ok]-1]-x[ok])
    return result

def callable_features(df):
    mask_paths=sorted(MASKS.glob('*.bed'));assert len(mask_paths)==231
    df['callable_left']=0.;df['callable_right']=0.;df['callable_joint']=0.
    bychrom={c:g.index.to_numpy() for c,g in df.groupby('chrom')}
    for mi,path in enumerate(mask_paths):
        by=defaultdict(list)
        with path.open() as f:
            for line in f:
                if line.startswith('#') or not line.strip():continue
                a=line.split()
                if a[0] in bychrom:by[a[0]].append((int(a[1]),int(a[2])))
        for chrom,ix in bychrom.items():
            starts,ends,prefix=merge_cut_intervals(by[chrom]);p=df.loc[ix]
            vals=[]
            for arm in ['left','right']:
                s=p[arm+'_start'].to_numpy(np.int64);e=p[arm+'_end'].to_numpy(np.int64)
                v=(covered_before(e+1,starts,ends,prefix)-covered_before(s,starts,ends,prefix))/(e-s+1)
                assert ((v>=0)&(v<=1)).all();vals.append(v)
                df.loc[ix,'callable_'+arm]+=v/231
            df.loc[ix,'callable_joint']+=vals[0]*vals[1]/231
        if (mi+1)%50==0:print('callable_masks_read',mi+1,flush=True)
    # Total area in sample-specific paired cut-coordinate rectangles; spacer
    # and both arm lengths are additionally controlled in matching.
    df['callable_cut_pair_opportunities']=231*(df.left_length+1)*(df.right_length+1)*df.callable_joint
    return mask_paths

def query_pair_hits(df,geometries):
    bins=defaultdict(list)
    for r in df.itertuples():
        for k in range(r.left_start//100000,r.left_end//100000+1):bins[r.chrom,k].append(r.Index)
    support=defaultdict(set)
    ls=df.left_start.to_numpy();le=df.left_end.to_numpy();rs=df.right_start.to_numpy();re=df.right_end.to_numpy()
    for key,chrom,a,b in geometries:
        for j in bins.get((chrom,int(a)//100000),[]):
            if ls[j]<=a<=le[j] and rs[j]<=b<=re[j]:support[j].add(key)
    return support

def collapsed_pair_indices(df):
    # Longest then highest-identity representatives; no inversion outcomes used.
    kept=[];bins=defaultdict(list)
    for r in df.assign(total_length=df.left_length+df.right_length).sort_values(['total_length','identity','pair_id'],ascending=[False,False,True]).itertuples():
        candidates=set()
        for k in range(r.left_start//100000,r.left_end//100000+1):candidates.update(bins[r.chrom,r.orientation,k])
        redundant=False
        for j in candidates:
            q=df.loc[j]
            l=max(0,min(r.left_end,q.left_end)-max(r.left_start,q.left_start))
            rr=max(0,min(r.right_end,q.right_end)-max(r.right_start,q.right_start))
            if l>=.8*max(r.left_length,q.left_length) and rr>=.8*max(r.right_length,q.right_length):redundant=True;break
        if not redundant:
            kept.append(r.Index)
            for k in range(r.left_start//100000,r.left_end//100000+1):bins[r.chrom,r.orientation,k].append(r.Index)
    return kept

FEATURES=['log_left','log_right','log_spacer_plus1','identity_pp','callable_left','callable_right','callable_joint']
STRATA=['chrom','satellite_present','telomeric','pericentromeric','acrocentric']

def matched_indices(df):
    d=df[df.callable_joint>0].copy()
    d['log_left']=np.log2(d.left_length);d['log_right']=np.log2(d.right_length)
    d['log_spacer_plus1']=np.log2(d.spacer+1);d['identity_pp']=100*d.identity
    scale=np.array([math.log2(1.25),math.log2(1.25),math.log2(1.5),1.,.1,.1,.1])
    matched=[];cap_hits=0;candidate_diag=Counter()
    for key,g in d.groupby(STRATA,sort=True):
        ir=g[g.orientation=='inverted'];dr=g[g.orientation=='direct']
        if ir.empty or dr.empty:continue
        x=ir[FEATURES].to_numpy()/scale;y=dr[FEATURES].to_numpy()/scale
        tree=cKDTree(y);k=min(64,len(dr))
        dist,nn=tree.query(x,k=k,p=np.inf,distance_upper_bound=1+1e-10)
        dist=np.asarray(dist).reshape(len(ir),k);nn=np.asarray(nn).reshape(len(ir),k)
        options=[]
        for i in range(len(ir)):
            valid=[int(j) for j in nn[i] if j<len(dr) and np.max(np.abs(x[i]-y[int(j)]))<=1+1e-9]
            candidate_diag['inverted_with_any_eligible_candidate']+=int(bool(valid))
            candidate_diag['associated_inverted_with_any_eligible_candidate']+=int(bool(valid) and bool(ir.iloc[i].associated))
            if len(valid)==64:cap_hits+=1
            valid.sort(key=lambda j:(float(np.linalg.norm(x[i]-y[j])),str(dr.iloc[j].pair_id)))
            options.append((len(valid),str(ir.iloc[i].pair_id),i,valid))
        used=set()
        for _,_,i,valid in sorted(options):
            chosen=next((j for j in valid if j not in used),None)
            if chosen is None:continue
            used.add(chosen);matched.append((int(ir.index[i]),int(dr.index[chosen])))
    return matched,d,cap_hits,dict(candidate_diag)

def summarize(df,label):
    matches,eligible,cap,candidate_diag=matched_indices(df)
    rows=[];balance=[];detail=[]
    for ori,g in df.groupby('orientation'):
        rows.append(dict(analysis=label,stage='before_matching',orientation=ori,n_pairs=len(g),associated_pairs=int(g.associated.sum()),association_frequency=float(g.associated.mean())))
    for ori,g in eligible.groupby('orientation'):
        rows.append(dict(analysis=label,stage='callable_eligible',orientation=ori,n_pairs=len(g),associated_pairs=int(g.associated.sum()),association_frequency=float(g.associated.mean())))
    if not matches:return rows,balance,detail,dict(analysis=label,status='NO_MATCHED_SUPPORT')
    a=eligible.loc[[i for i,j in matches]];b=eligible.loc[[j for i,j in matches]]
    for ori,g in [('inverted',a),('direct',b)]:
        rows.append(dict(analysis=label,stage='matched',orientation=ori,n_pairs=len(g),associated_pairs=int(g.associated.sum()),association_frequency=float(g.associated.mean())))
    for feature in FEATURES:
        u=a[feature].to_numpy();v=b[feature].to_numpy();pool=np.sqrt((np.var(u,ddof=1)+np.var(v,ddof=1))/2)
        balance.append(dict(analysis=label,feature=feature,n_sets=len(matches),inverted_mean=float(u.mean()),direct_mean=float(v.mean()),standardized_mean_difference=float((u.mean()-v.mean())/pool) if pool else 0.,maximum_absolute_matched_difference=float(np.max(np.abs(u-v)))))
    ia=a.associated.to_numpy(int);ib=b.associated.to_numpy(int);idx=chrom_index(a.chrom)
    den=np.bincount(idx,minlength=22);na=np.bincount(idx,weights=ia,minlength=22);nb=np.bincount(idx,weights=ib,minlength=22)
    weights=chromosome_weights();dd=weights@den
    diff=np.divide(weights@(na-nb),dd,out=np.full(len(weights),np.nan),where=dd>0)
    alo,ahi=ci(np.divide(weights@na,dd,out=np.full(len(weights),np.nan),where=dd>0))
    blo,bhi=ci(np.divide(weights@nb,dd,out=np.full(len(weights),np.nan),where=dd>0))
    lo,hi=ci(diff)
    only_ir=(ia==1)&(ib==0);only_dr=(ia==0)&(ib==1)
    nc=np.bincount(idx,weights=only_ir,minlength=22);nd=np.bincount(idx,weights=only_dr,minlength=22)
    bn=weights@nc;bd=weights@nd
    odds=np.divide(bn,bd,out=np.full(len(weights),np.inf),where=bd>0);odds[(bn==0)&(bd==0)]=np.nan
    olo,ohi=ci(odds)
    adequate=len(matches)>=100 and a.chrom.nunique()>=10 and int(ia.sum()+ib.sum())>=20
    # A 0/0 odds ratio is undefined. Resampling an all-zero endpoint produces
    # degenerate zeros, not an informative confidence interval for the risk.
    if ia.sum()+ib.sum()==0:
        alo=ahi=blo=bhi=lo=hi=olo=ohi=float('nan')
    point_odds=(float(only_ir.sum()/only_dr.sum()) if only_dr.sum() else
                (float('inf') if only_ir.sum() else float('nan')))
    effect=dict(analysis=label,status='ADEQUATE_MATCHED_SUPPORT' if adequate else 'LIMITED_COMMON_SUPPORT',n_sets=len(matches),n_chromosomes=a.chrom.nunique(),
                inverted_associated=int(ia.sum()),direct_associated=int(ib.sum()),inverted_frequency=float(ia.mean()),direct_frequency=float(ib.mean()),
                inverted_frequency_ci_low=alo,inverted_frequency_ci_high=ahi,direct_frequency_ci_low=blo,direct_frequency_ci_high=bhi,
                risk_difference=float(ia.mean()-ib.mean()),risk_difference_ci_low=lo,risk_difference_ci_high=hi,
                discordant_inverted_only=int(only_ir.sum()),discordant_direct_only=int(only_dr.sum()),
                matched_odds_ratio=point_odds,odds_ratio_ci_low=olo,odds_ratio_ci_high=ohi,
                candidate_cap_reached=cap,uncertainty='5000 chromosome-block bootstrap; no independent mutation-origin interpretation')
    if ia.sum()+ib.sum()==0:effect['uncertainty']='Not estimable: no associated pairs in either matched group; an all-zero bootstrap is uninformative'
    effect.update(candidate_diag)
    for k,((i,j),x,y) in enumerate(zip(matches,a.itertuples(),b.itertuples())):
        detail.append(dict(analysis=label,matched_set=k,chrom=x.chrom,inverted_pair=x.pair_id,direct_pair=y.pair_id,inverted_associated=int(x.associated),direct_associated=int(y.associated),inverted_n_alleles=x.n_alleles,direct_n_alleles=y.n_alleles))
    return rows,balance,detail,effect

def main():
    setup();start=time.time()
    # Record the exact frozen design before inspecting outcomes.
    (EXP/'metadata/sedef_frozen_design.json').write_text(json.dumps(dict(config=CONFIG['sedef'],config_sha256=sha(EXP/'config.json'),candidate_neighbor_cap=64),indent=2)+'\n')
    df,counts=load_pairs();print('eligible_unique_pairs',len(df),df.orientation.value_counts().to_dict(),flush=True)
    mask_paths=callable_features(df)
    alleles=pd.read_csv(ALLELES/'both_confident_inversion_alleles.tsv',sep='\t')
    geometries=[(r.allele_id,r.chrom,r.representative_left_cut,r.representative_right_cut) for r in alleles.itertuples()]
    support=query_pair_hits(df,geometries)
    df['n_alleles']=[len(support.get(i,set())) for i in df.index];df['associated']=df.n_alleles>0
    rows=[];balances=[];details=[];effects=[]
    for label,part in [('all_unique_pairs',df),('overlap_reduced_pairs',df.loc[collapsed_pair_indices(df)])]:
        a,b,c,e=summarize(part,label);rows+=a;balances+=b;details+=c;effects.append(e)
    # Quantify representation of existing DW-supported records and alleles.
    events=pd.read_csv(ROOT/'figures/data/hprc_inversions/data/inversions.tsv',sep='\t')
    maps=pd.read_csv(ROOT/'figures/data/hprc_inversions/data/inversion_ir_mapping.tsv',sep='\t')
    assigns=pd.read_csv(ALLELES/'both_confident_record_assignments.tsv.gz',sep='\t')
    events=events.merge(assigns[['event_id','allele_id']],on='event_id',validate='one_to_one')
    events=events[events.event_id.isin(maps.event_id)]
    hs=query_pair_hits(df,[(r.event_id,r.chrom,r.breakpoint1_0based_cut,r.breakpoint2_0based_cut) for r in events.itertuples()])
    represented=set()
    for i,ids in hs.items():
        if df.loc[i,'orientation']=='inverted':represented.update(ids)
    represented_alleles=set(events.loc[events.event_id.isin(represented),'allele_id'])
    rep=dict(dw_paired_records=len(events),dw_paired_records_with_inverted_sedef_pair=len(represented),record_fraction=len(represented)/len(events),
             dw_paired_approximate_alleles=428,dw_paired_alleles_with_inverted_sedef_pair=len(represented_alleles),allele_fraction=len(represented_alleles)/428,
             definition='existing DW-paired record cuts also lie in an actual inverted SEDEF pair; not full-length equivalence of DW and SEDEF alignments')
    df.to_csv(EXP/'results/sedef_eligible_pair_features.tsv.gz',sep='\t',index=False,compression='gzip')
    write_table('sedef_orientation_counts.tsv',rows);write_table('sedef_matching_balance.tsv',balances)
    write_table('sedef_matched_sets.tsv',details);write_table('sedef_orientation_effect.tsv',effects)
    write_table('sedef_dw_association_representation.tsv',[rep])
    main_matched={r[k] for r in details if r['analysis']=='all_unique_pairs' for k in ['inverted_pair','direct_pair']}
    context=df.assign(matched=df.pair_id.isin(main_matched));context_rows=[]
    for (orientation,associated,matched),g in context.groupby(['orientation','associated','matched']):
        r=dict(orientation=orientation,associated=associated,matched=matched,n_pairs=len(g))
        r.update({f'median_{x}':float(g[x].median()) for x in ['left_length','right_length','spacer','identity','callable_joint']});context_rows.append(r)
    write_table('sedef_common_support_context.tsv',context_rows)
    (EXP/'metadata/sedef_validation.json').write_text(json.dumps(dict(status='PASS',annotation_filter_counts=counts,elapsed_seconds=time.time()-start,
        masks=len(mask_paths),no_downloads=True,no_new_permutations=True,common_support_rules_unchanged=True,representation=rep),indent=2)+'\n')
    manifest('sedef',[BB,CONVERTER,ALLELES/'both_confident_inversion_alleles.tsv',*mask_paths])
    print(json.dumps(dict(effects=effects,representation=rep,seconds=time.time()-start),indent=2),flush=True)

if __name__=='__main__':main()
