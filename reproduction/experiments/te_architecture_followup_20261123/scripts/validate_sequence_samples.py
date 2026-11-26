"""Bounded sequence validation of short Alu pairs and stratified full-arm L1 pairs."""
import csv
import gzip
import hashlib
import json
import re
import subprocess
import tempfile
from collections import defaultdict
import edlib
import numpy as np
import pandas as pd
from common import EXP, ROOT, OLD, SIZES, LABELS, table

alu=pd.read_csv(EXP/'data/alu_alignment_sample.tsv',sep='\t')
l1=pd.read_csv(EXP/'data/l1_alignment_sample.tsv',sep='\t')
requests=defaultdict(list)
for kind,frame in [('Alu',alu),('L1',l1)]:
    for row in frame.to_dict('records'):
        row['kind']=kind
        requests[row['chrom']].append(row)

# Use full annotated blocks for each focal label on each arm.
annotations=defaultdict(lambda:defaultdict(list))
for chrom in requests:
    with (EXP/f'data/repeat_blocks/{chrom}.tsv').open() as f:
        for line in f:
            a,b,label,family,strand,copy=line.rstrip('\n').split('\t')
            if family in ('L1','Alu'):
                annotations[chrom][label].append((int(a),int(b)))
                if family=='L1':
                    annotations[chrom]['__any_L1__'].append((int(a),int(b)))
    for label in annotations[chrom]:annotations[chrom][label].sort()

complement=bytes.maketrans(b'ACGTNacgtn',b'TGCANtgcan')
def rc(sequence):return sequence.translate(complement)[::-1]
def mask(chrom,label,start,end):
    result=np.zeros(end-start,dtype=bool)
    for a,b in annotations[chrom][label]:
        if a>=end:break
        if b>start:result[max(0,a-start):min(end-start,b-start)]=True
    return result


def contribution(cigar,left_mask,right_mask,tpos,qpos):
    total=joint=left_only=right_only=0
    for amount,operation in re.findall(r'(\d+)([MID=X])',cigar):
        n=int(amount)
        if operation in 'M=X':
            l=left_mask[tpos:tpos+n];r=right_mask[qpos:qpos+n]
            assert len(l)==len(r)==n
            joint+=int((l&r).sum());left_only+=int(l.sum());right_only+=int(r.sum());total+=n
            tpos+=n;qpos+=n
        elif operation=='I':qpos+=n
        elif operation=='D':tpos+=n
    return dict(aligned_pair_columns=total,joint_focal_columns=joint,left_focal_aligned_bp=left_only,right_focal_aligned_bp=right_only,joint_focal_fraction=joint/total if total else 0)

rows=[]
with tempfile.TemporaryDirectory(prefix='dwirf_te_sequence_') as temp:
    def examine(chrom,sequence):
        for r in requests.get(chrom,[]):
            r=dict(r)
            a,b,c,d=(int(r[k]) for k in ['left_start','left_end','right_start','right_end'])
            left=bytes(sequence[a:b]);right=bytes(sequence[c:d]);label=r['subfamily']
            assert len(left)==b-a and len(right)==d-c
            r.update(left_sha256=hashlib.sha256(left).hexdigest(),right_sha256=hashlib.sha256(right).hexdigest(),sequence_substrate_class='unresolved')
            if max(len(left),len(right))>100000:
                r['alignment_status']='above_100kb_resource_limit';rows.append(r);continue
            lm=mask(chrom,label,a,b);rm=mask(chrom,label,c,d)[::-1]
            if r['kind']=='L1':
                family_left=mask(chrom,'__any_L1__',a,b)
                family_right=mask(chrom,'__any_L1__',c,d)[::-1]
            if r['kind']=='Alu':
                result=edlib.align(rc(right).decode(),left.decode(),mode='NW',task='path')
                cigar=result['cigar'];operations=re.findall(r'(\d+)([=XID])',cigar)
                columns=sum(int(n) for n,op in operations)
                identity=1-result['editDistance']/columns
                r.update(cigar=cigar,alignment_identity=identity,left_alignment_coverage=1.,right_alignment_coverage=1.)
                r.update(contribution(cigar,lm,rm,0,0))
                passed=min(len(left),len(right))>=200 and identity>=.8
                r['alignment_status']='supported' if passed else 'failed_global_80pct_identity'
            else:
                target=EXP/'data/unused'
                fa=f'{temp}/left.fa';query=f'{temp}/right.fa'
                with open(fa,'wb') as h:h.write(b'>left\n'+left+b'\n')
                with open(query,'wb') as h:h.write(b'>right\n'+right+b'\n')
                command=['minimap2','-t1','-xasm20','-k13','-w5','-N10','-c','--eqx',fa,query]
                result=subprocess.run(command,check=True,capture_output=True,text=True)
                r['paf']=result.stdout.strip().replace('\n','|').replace('\t',' ')
                candidates=[]
                for line in result.stdout.splitlines():
                    z=line.split('\t');span=min(int(z[3])-int(z[2]),int(z[8])-int(z[7]));identity=int(z[9])/int(z[10])
                    if z[4]=='-' and span>=1000 and identity>=.8:
                        candidates.append(z)
                candidates.sort(key=lambda z:int(z[9]),reverse=True)
                if not candidates:
                    r['alignment_status']='no_qualifying_inverted_alignment';rows.append(r);continue
                best=candidates[0];qstart,qend,tstart,tend=map(int,[best[2],best[3],best[7],best[8]])
                lc=(tend-tstart)/len(left);rr=(qend-qstart)/len(right)
                r.update(alignment_identity=int(best[9])/int(best[10]),left_alignment_coverage=lc,right_alignment_coverage=rr)
                cigar=next(z[5:] for z in best[12:] if z.startswith('cg:Z:'))
                r['cigar']=cigar
                r.update(contribution(cigar,lm,rm,tstart,len(right)-qend))
                family_result=contribution(cigar,family_left,family_right,tstart,len(right)-qend)
                r.update({f'any_L1_{key}':value for key,value in family_result.items()})
                ambiguous=False
                for other in candidates[1:]:
                    if int(other[9])<.95*int(best[9]):continue
                    oqs,oqe,ots,ote=map(int,[other[2],other[3],other[7],other[8]])
                    shared_q=max(0,min(qend,oqe)-max(qstart,oqs))/max(qend-qstart,oqe-oqs)
                    shared_t=max(0,min(tend,ote)-max(tstart,ots))/max(tend-tstart,ote-ots)
                    if min(shared_q,shared_t)<.8:ambiguous=True
                passed=min(lc,rr)>=.5 and not ambiguous
                r['alignment_status']='competing_alignment_blocks' if ambiguous else 'supported' if passed else 'alignment_covers_less_than_half_of_full_arm'
            if passed:
                fraction=r['joint_focal_fraction']
                if r['kind']=='L1':
                    r['focal_sequence_substrate_class']='focal-subfamily-dominated' if fraction>=.5 else 'mixed' if fraction>=.1 else 'limited_focal_correspondence'
                    fraction=r['any_L1_joint_focal_fraction']
                r['sequence_substrate_class']='L1-dominated' if fraction>=.5 else 'mixed' if fraction>=.1 else 'incidental'
                if r['kind']=='Alu':
                    r['sequence_substrate_class']='Alu-dominated' if fraction>=.5 else 'mixed' if fraction>=.1 else 'incidental'
            rows.append(r)
        print(chrom,'validated',len(requests.get(chrom,[])),flush=True)
    chrom=None;sequence=bytearray()
    with gzip.open(ROOT/'data/t2t_hs1/hs1.fa.gz','rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if chrom in requests:examine(chrom,sequence)
                chrom=line[1:].split()[0].decode();sequence=bytearray()
            elif chrom in requests:sequence.extend(line.strip().upper())
    if chrom in requests:examine(chrom,sequence)
result=pd.DataFrame(rows)
assert len(result)==len(alu)+len(l1)
for kind,name in [('Alu','alu_sequence_validation'),('L1','l1_full_arm_sequence_validation')]:
    table(result[result.kind==kind],name)

# Reuse the old 480 targeted L1 sequence tests and explicitly measure their full-arm coverage.
old=pd.read_csv(OLD/'results/sequence_validated_pair_sample.tsv.gz',sep='\t')
old=old[old.group.isin(LABELS)].copy()
old['left_full_arm_length']=old.left_end-old.left_start+1
old['right_full_arm_length']=old.right_end-old.right_start+1
old['supported_L1_span_fraction_of_left_full_arm']=old.aligned_min_bp/old.left_full_arm_length
old['supported_L1_span_fraction_of_right_full_arm']=old.aligned_min_bp/old.right_full_arm_length
old['L1_span_majority_of_both_full_arms']=(old.result=='supported')&(old.supported_L1_span_fraction_of_left_full_arm>=.5)&(old.supported_L1_span_fraction_of_right_full_arm>=.5)
table(old,'l1_existing_sequence_evidence_reuse')
