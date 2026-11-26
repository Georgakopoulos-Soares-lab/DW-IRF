"""Copy sources and add target-restricted, diagnostic-only gate logging."""
from pathlib import Path
import shutil,subprocess,json,hashlib,argparse
ap=argparse.ArgumentParser();ap.add_argument('--native-intervals',action='store_true');args=ap.parse_args()
P=Path(__file__).resolve().parent;ROOT=P.parents[2];src=ROOT.parent/'algorithms/DW-IRF/full_source';dst=P/'trace_source';dst.mkdir(exist_ok=True)
for f in src.iterdir():
 if f.suffix in ['.h','.c'] or f.name=='Makefile':shutil.copyfile(f,dst/f.name)
f=dst/'irf.3.c';s=f.read_text();anchor='static int DWIRF_D =';pos=s.index(anchor)
helper='''static int DIAG_target(int t, int i) {
 const char *x=getenv("DIAG_CENTERS"); const char *b=getenv("DIAG_SCAN_START"); const char *e=getenv("DIAG_SCAN_END");
 if(!x||!b||!e||i<atoi(b)||i>atoi(e)) return 0;
 while(*x){int v=atoi(x);if(abs(t-v)<=75)return 1;while(*x&&*x!=',')x++;if(*x)x++;}return 0;
}
'''
s=s[:pos]+helper+s[pos:]
needle='''if((2*i-index>=rnkp*2)''';assert s.count(needle)==1
s=s.replace(needle,'''if (DIAG_target(index,i)) fprintf(stderr,"DIAG_PRELIM g=%d h=%d i=%d center2=%d rnkp=%d interval=%d im=%.9f required=%.9f\\n",g,h,i,index,rnkp,intervalsize,intervalmatches3(i,g,cindex,h),frequent_center_ratio*rnkp*DWIRF_center_threshold_multiplier);
              '''+needle);f.write_text(s)
f=dst/'centerlist.11.03.h';s=f.read_text();start=s.index('int TestIntervalCriteria34(');a=s[:start];s=s[start:]
s=s.replace('if(m>t_matches) {','if(m>t_matches) {\n                if(DIAG_target(t,i)) fprintf(stderr,"DIAG_DOMINANT g=%d i=%d center2=%d target=%.9f neighbor=%.9f neighbor_slot=%d\\n",g,i,t,t_matches,m,fc);')
needle='if(sum>=intervalsg->RNKP[h]*DWIRF_center_threshold_multiplier_value())';assert s.count(needle)==1
s=s.replace(needle,'if(DIAG_target(t,i)) fprintf(stderr,"DIAG_SUM g=%d i=%d center2=%d sum=%.9f required=%.9f pass=%d\\n",g,i,t,sum,intervalsg->RNKP[h]*DWIRF_center_threshold_multiplier_value(),sum>=intervalsg->RNKP[h]*DWIRF_center_threshold_multiplier_value());\n\t'+needle);f.write_text(a+s)
# Header uses the helper before the function definition in the main source.
f=dst/'irf.3.c';s=f.read_text();s='static int DIAG_target(int t,int i);\n'+s;f.write_text(s)
if args.native_intervals:
 f=dst/'irf.3.c';f.write_text(f.read_text().replace('  DWIRF_apply_interval_size();','  if (getenv("DIAG_NATIVE_INTERVALS") == NULL) DWIRF_apply_interval_size();'))
with (P/'trace_build.log').open('w') as log:subprocess.run(['make','-C',str(dst),'CC=clang','CFLAGS=-O2 -std=gnu89','dw_irf'],stdout=log,stderr=subprocess.STDOUT,check=True)
(P/('native_trace_source_manifest.json' if args.native_intervals else 'trace_source_manifest.json')).write_text(json.dumps({'original_source':str(src),'source_sha256':hashlib.sha256((src/'irf.3.c').read_bytes()).hexdigest(),'trace_sha256':hashlib.sha256((dst/'irf.3.c').read_bytes()).hexdigest(),'scope':'diagnostic logging only; no gate outcome or interval modifications'},indent=2)+'\n')
print(dst/'dw_irf')
