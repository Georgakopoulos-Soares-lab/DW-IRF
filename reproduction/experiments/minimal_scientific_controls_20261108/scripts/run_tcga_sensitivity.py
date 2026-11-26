"""Execute the one approved 200-shift QC comparison using original geometry."""
import argparse,concurrent.futures,json,os,resource,subprocess,time,sys
from pathlib import Path

def worker(cmd):
    resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3))
    subprocess.run(cmd,check=True)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path,required=True);a=ap.parse_args();exp=a.work
 old=Path(str(Path(os.environ.get('DWIRF_SCRATCH_ROOT', 'results/scratch')) / 'experiments/tcga_sv_ir_enrichment_hg38_20260910'))
 staged=old/'input/tcga_svs'
 src=staged if staged.is_dir() else Path(str(Path(os.environ.get('DWIRF_TCGA_SV_DIR', 'data/tcga_sv'))))
 ir=Path(str(Path(os.environ.get('DWIRF_WORK_ROOT', 'results')) / 'full_genome_sweep_hg38_p32_20260730'))
 sizes=old/'metadata/hg38.chrom.sizes.tsv'
 start=time.time()
 subprocess.run([sys.executable,'-B',str(exp/'scripts/prepare_tcga_quality.py'),'--work',str(exp),'--original-callsets',str(old/'derived/callsets.tsv'),'--bedpe-root',str(src)],check=True)
 for k in ['counts','observed']:(exp/'tcga'/k).mkdir(exist_ok=True)
 cmds=[]
 for chrom in [f'chr{i}' for i in range(1,23)]+['chrX','chrY']:
  cmds.append([str(exp/'bin/tcga_quality'),chrom,str(exp/'tcga/events'/f'{chrom}.tsv'),str(ir),str(sizes),
      str(exp/'tcga/counts'/f'{chrom}.tsv'),str(exp/'tcga/observed'/f'{chrom}.tsv'),'200'])
 # Four workers x <=6 GiB virtual memory, plus the small parent. At most four
 # single-threaded engines use the approved eight CPU slots.
 with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:list(pool.map(worker,cmds))
 subprocess.run([sys.executable,'-B',str(exp/'scripts/summarize_tcga_quality.py'),'--work',str(exp),'--iterations','200'],check=True)
 (exp/'results/tcga_execution.json').write_text(json.dumps(dict(status='PASS',processed_BEDPE_input_root=str(src),elapsed_seconds=time.time()-start,commands=cmds,iterations=200),indent=2)+'\n')

if __name__=='__main__':main()
