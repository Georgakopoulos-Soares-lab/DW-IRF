"""Stream each existing nonhuman catalogue exactly once; no expanded files."""
import argparse,csv,json,resource,subprocess,time
from pathlib import Path

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path,required=True);a=ap.parse_args();exp=a.work
 resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))
 (exp/'results').mkdir(exist_ok=True);(exp/'logs').mkdir(exist_ok=True)
 records=[];start=time.time()
 for r in csv.DictReader((exp/'metadata/primate_catalogue_manifest.tsv').open(),delimiter='\t'):
  src=Path(r['catalogue']);prefix=exp/'results'/r['species'];cmd=[str(exp/'bin/catalogue_distributions'),r['species'],str(prefix)]
  t=time.time()
  if src.suffix=='.zst':
   dec=subprocess.Popen(['zstdcat',str(src)],stdout=subprocess.PIPE)
   p=subprocess.run(cmd+['-'],stdin=dec.stdout,check=True);dec.stdout.close()
   if dec.wait()!=0:raise RuntimeError('decompressor failed')
  else:subprocess.run(cmd+[str(src)],check=True)
  rows=list(csv.DictReader(Path(str(prefix)+'.summary.tsv').open(),delimiter='\t'))
  assert all(int(x['n_calls'])==int(r['expected_count']) for x in rows)
  records.append(dict(species=r['species'],source=str(src),stored_bytes=src.stat().st_size,expected_count=int(r['expected_count']),
                      elapsed_seconds=time.time()-t,source_sha256_from_existing_manifest=r['expected_sha256'],
                      hash_recomputed=False,reason='Avoid second full shared-filesystem scan; existing certified manifest retained'))
 (exp/'results/primate_stream_validation.json').write_text(json.dumps(dict(status='PASS',records=records,elapsed_seconds=time.time()-start,
      histogram_bins='arm/spacer: log10(value+1), 32 bins per decade; identity: 0.3125 percentage-point bins',
      quantiles='median histogram-bin bounds, not exact new quantiles',no_IRF_rerun=True,no_expanded_catalogues=True),indent=2)+'\n')

if __name__=='__main__':main()
