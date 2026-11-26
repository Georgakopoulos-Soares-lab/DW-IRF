"""One read of existing BEDPEs; retain original selection and one frozen QC rule.

Runs only inside the new scratch workspace. No GDC calls, original writes or
patient identifiers are emitted in aggregate outputs.
"""
import argparse,csv,importlib.util,json,time
from collections import Counter
from pathlib import Path

def parse_info(text):return dict((x.split('=',1)+[''])[:2] for x in text.split(';') if x)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path,required=True);ap.add_argument('--original-callsets',type=Path,required=True)
 ap.add_argument('--bedpe-root',type=Path,required=True);ap.add_argument('--max-files',type=int,default=0);a=ap.parse_args()
 spec=importlib.util.spec_from_file_location('saved_prepare',Path(__file__).resolve().parents[2]/'tcga_sv_ir_enrichment_hg38_20260910/prepare_sv_inputs.py')
 old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
 out=a.work/'tcga';out.mkdir(exist_ok=True);(out/'events').mkdir(exist_ok=True)
 cs=list(csv.DictReader(a.original_callsets.open(),delimiter='\t'));assert len(cs)==6636
 handles={};writers={}
 for chrom in old.CHROMS:
  h=(out/'events'/f'{chrom}.tsv').open('w');handles[chrom]=h
  w=csv.writer(h,delimiter='\t');w.writerow(['event_index','callset_index','pos1','pos2','group','high_quality']);writers[chrom]=w
 counts=Counter();dens=[];event=0;start=time.monotonic()
 rule=dict(minimum_contig_fragment_mapq=30,require_MAPQ_in_both_INFO_fields=True,exclude_IMPRECISE_in_either_INFO=True,
           missing_or_nonscalar_MAPQ='excluded from quality subset, retained in original subset',
           interpretation='contig-fragment alignment MAPQ; two fields are not assumed statistically independent',
           coordinate_and_original_selection='exact original prepare_sv_inputs helpers and selection',null_iterations=200,seed_base=20260910)
 (out/'frozen_quality_rule.json').write_text(json.dumps(rule,indent=2)+'\n')
 try:
  for row in cs[:a.max_files or len(cs)]:
   ci=int(row['callset_index']);tumor=int(row['tumor_index']);den=[0]*6
   path=a.bedpe_root/row['file_id']/row['filename'];seen=set()
   with path.open() as h:
    fields=h.readline().strip().lstrip('#').split('\t')
    for r in csv.DictReader(h,fieldnames=fields,delimiter='\t'):
     raw='\t'.join(r.get(x,'') for x in fields)
     if raw in seen:counts['exact_text_duplicates']+=1;continue
     seen.add(raw)
     try:
      c1=old.normalize_chrom(r['chrom1']);c2=old.normalize_chrom(r['chrom2'])
      p1=old.parse_pos(r['info1']);p2=old.parse_pos(r['info2']);int(r['start1']);int(r['start2'])
     except (ValueError,TypeError,KeyError):counts['malformed']+=1;continue
     if c1 not in old.CHROM_SET or c2 not in old.CHROM_SET:counts['noncanonical']+=1;continue
     if p1 is None or p2 is None:counts['missing_pos']+=1;continue
     counts['retained_original']+=1;counts['filter_'+r['filter']]+=1
     x,y=parse_info(r['info1']),parse_info(r['info2']);qs=[]
     for side,z in [(1,x),(2,y)]:
      try:q=int(z['MAPQ']);counts[f'MAPQ{side}_integer']+=1
      except (KeyError,ValueError):q=-1;counts[f'MAPQ{side}_missing_or_invalid']+=1
      qs.append(q)
     imprecise='IMPRECISE' in x or 'IMPRECISE' in y
     hq=int(min(qs)>=30 and not imprecise)
     counts['retained_high_quality']+=hq;counts['imprecise_either']+=int(imprecise)
     counts['excluded_quality_missing_or_invalid']+=int(min(qs)<0)
     ori=old.strand_code(r['strand1'],r['strand2']);intra=c1==c2
     group=1 if ori in ['++','--'] else 2 if ori in ['+-','-+'] else -1
     den[0]+=1;den[3]+=hq
     if intra and group>0:
      den[group]+=1;den[3+group]+=hq
      writers[c1].writerow([event,ci,p1,p2,group,hq])
     elif intra:raise ValueError('Unexpected unknown orientation in retained cohort')
     event+=1
   dens.append([ci,tumor,*den]);counts['files']+=1
 except Exception:
  raise
 finally:
  for h in handles.values():h.close()
 with (out/'callset_denominators.tsv').open('w') as h:
  w=csv.writer(h,delimiter='\t');w.writerow(['callset_index','tumor_index','original_all','original_same_sign','original_opposite_sign','high_quality_all','high_quality_same_sign','high_quality_opposite_sign']);w.writerows(dens)
 if not a.max_files:
  assert counts['retained_original']==2335956
  assert counts['filter_PASS']==2335956
 (out/'preparation_summary.json').write_text(json.dumps(dict(counts=counts,elapsed_seconds=time.monotonic()-start,full_cohort=not bool(a.max_files),rule=rule),indent=2)+'\n')
 print(json.dumps(dict(counts=counts,elapsed_seconds=time.monotonic()-start),indent=2))

if __name__=='__main__':main()
