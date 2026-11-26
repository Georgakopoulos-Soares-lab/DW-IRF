from pilot import *
import gzip
out=P/'orth_validation'
m={(r['locus'],r['species']):r for r in read(out/'split.orthology_mapping.tsv')}
calls=read(out/'split.architecture_classifications.tsv')
hum={r['locus']:r for r in read(P/'results/selected_human_loci.tsv')}
rows=[]
for manifest in read(P/'config/catalogue_manifest.tsv'):
 sp=manifest['species']; pairs=defaultdict(list)
 for r in calls:
  if r['species']!=sp or not r['state'].startswith('INVERTED'):continue
  h=hum[r['locus']]
  row=dict(locus=r['locus'],species=sp,human_left=int(h['le'])-int(h['ls']),human_right=int(h['re'])-int(h['rs']),human_spacer=r['human_spacer'],target_core1=int(r['block1_end'])-int(r['block1_start']),target_core2=int(r['block2_end'])-int(r['block2_start']),target_core_gap=r['target_spacer'],query1_coverage=r['query1_coverage'],query2_coverage=r['query2_coverage'],matches=0)
  chrom=m[r['locus'],sp]['chrom']; pairs[chrom].append((r,row));rows.append(row)
 if not pairs:continue
 path=manifest['catalogue'];proc=subprocess.Popen(['zstdcat',path],stdout=subprocess.PIPE,text=True) if path.endswith('.zst') else None
 f=proc.stdout if proc else open(path); header=next(f).strip().split('\t');assert header[:9]==['raw_call_id','D','W','interval_size','chrom','left_start','left_end','right_start','right_end']
 for line in f:
  z=line.split('\t',9)
  if z[4] not in pairs:continue
  a,b,c,d=map(int,z[5:9]);a-=1;c-=1
  for r,row in pairs[z[4]]:
   u,v,w,x=map(int,(r['block1_start'],r['block1_end'],r['block2_start'],r['block2_end']))
   l=ov(a,b,u,v)/(v-u);rr=ov(c,d,w,x)/(x-w)
   if min(l,rr)<.8:continue
   row['matches']+=1
   score=min(l,rr)
   if score>row.get('min_core_overlap',-1):row.update(native_call=z[0],native_left=b-a,native_right=d-c,native_gap=c-b,min_core_overlap=score)
 f.close()
 if proc:assert proc.wait()==0
write(out/'native_geometry.tsv',rows)
