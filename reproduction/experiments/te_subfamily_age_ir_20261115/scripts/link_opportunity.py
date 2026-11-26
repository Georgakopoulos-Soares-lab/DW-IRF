import pandas as pd, subprocess,tempfile
from pathlib import Path
from base import P,O,ROOT
o=pd.read_csv(O/'opportunity_sequence_sample.tsv.gz',sep='\t');o['draw_id']=range(len(o))
with tempfile.TemporaryDirectory() as d:
 p=Path(d);f=p/'queries';bin=p/'link'
 with f.open('w') as h:
  for r in o.query("orientation=='inverted' and result=='supported'").itertuples():
   hits=[]
   for line in r.paf.split('|'):
    z=line.split();al=min(int(z[3])-int(z[2]),int(z[8])-int(z[7]));ident=int(z[9])/int(z[10])
    if z[4]=='-' and al>=1000 and ident>=.8:hits.append((al,ident,z))
   _,_,z=max(hits)
   a,b=r.seq1_start+int(z[7]),r.seq1_start+int(z[8]);c,e=r.seq2_start+int(z[2]),r.seq2_start+int(z[3])
   h.write(f'{r.draw_id}\t{r.chrom}\t{a}\t{b}\t{c}\t{e}\n')
 subprocess.run(['clang++','-std=c++17','-O3',str(P/'scripts/link_opportunity.cpp'),'-o',str(bin)],check=True)
 raw=subprocess.check_output([str(bin),str(f),str(ROOT/'data/ir_catalogs/t2t_chm13v2_all_retained_irs.bed')],text=True)
 m={int(a):int(b) for a,b in (s.split() for s in raw.splitlines())}
o['catalogue_coordinate_matches']=o.draw_id.map(m)
assert len(m)==len(o.query("orientation=='inverted' and result=='supported'"))
o[['draw_id','chrom','subfamily','orientation','full_frame_N','inclusion_probability','result','catalogue_coordinate_matches']].to_csv(O/'opportunity_catalogue_matches.tsv',sep='\t',na_rep='NA',index=False)
print(len(m),'tested',sum(v>0 for v in m.values()),'coordinate supported')
