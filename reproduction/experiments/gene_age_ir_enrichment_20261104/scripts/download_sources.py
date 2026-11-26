"""Download only the published source supplement and HGNC identifier bridge."""
import sys
sys.dont_write_bytecode=True
from settings import *
import urllib.request,json,hashlib,zipfile
from datetime import datetime,timezone

SOURCES={
 'stein_hoshen_2021_supplement.zip':'https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs12864-021-08066-3/MediaObjects/12864_2021_8066_MOESM1_ESM.zip',
 'hgnc_complete_set.txt':'https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt',
}
def main():
    rows=[]
    for name,url in SOURCES.items():
        path=EXP/'data'/name;modified='';downloaded=False
        if not path.exists():
            with urllib.request.urlopen(url,timeout=90) as r:
                raw=r.read(100*1024**2);modified=r.headers.get('Last-Modified','')
            if len(raw)>=100*1024**2:raise RuntimeError('Unexpected source download size')
            path.write_bytes(raw);downloaded=True
        raw=path.read_bytes();rows.append(dict(path=str(path),url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),last_modified=modified,downloaded_this_execution=downloaded,recorded_utc=datetime.now(timezone.utc).isoformat()))
    with zipfile.ZipFile(EXP/'data/stein_hoshen_2021_supplement.zip') as z:
        workbook=EXP/'data/gene_age_source_stein_hoshen_2021.xlsx'
        if not workbook.exists():workbook.write_bytes(z.read('TABLE S2_HUMAN full PIVOT.xlsx'))
    (EXP/'metadata/download_manifest.json').write_text(json.dumps(rows,indent=2)+'\n')
    print('Downloaded/reused',sum(r['bytes']for r in rows),'external bytes; no new gene coordinates or IR calls',flush=True)
if __name__=='__main__':main()
