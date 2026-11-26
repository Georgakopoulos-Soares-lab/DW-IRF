"""Full-resolution remote bigWig access with a strict bounded byte-range cache.

Reads the spatial index to plan the complete required transfer before fetching
score blocks. The 17-way bigWig is never downloaded in full or made into a
whole-genome bedGraph. A separate proxy process avoids the libBigWig GIL lock.
"""
import sys
sys.dont_write_bytecode=True
import json,struct,bisect,threading,urllib.request,urllib.error,hashlib,http.server,http.client,multiprocessing,re
from concurrent.futures import ThreadPoolExecutor,as_completed
import os
from pathlib import Path
EXP=OUT=Path(os.environ["DEPTH_TRACK_WORK"])
LOCAL=True
def require_batch():
    assert os.environ.get("SLURM_JOB_ID")
BLOCK=128*1024

class RangeCache:
    def __init__(self):
        self.info=json.loads((EXP/'inputs.json').read_text());self.url=self.info['url'];self.size=self.info['remote_bytes']
        self.cap=self.info['download_cap_bytes']-self.info['annotation_bytes']-1_000_000
        self.path=EXP/'range_cache';self.path.mkdir(exist_ok=True);self.journal=self.path/'transfers.jsonl'
        self.blocks={};self.transferred=0;self.reserved=0;self.lock=threading.Lock();self.guards={};self.failures=0
        if self.journal.exists():
            for line in self.journal.read_text().splitlines():
                v=json.loads(line);self.transferred+=v.get('downloaded_bytes',0) or (BLOCK if 'error' in v else 0)
                self.failures+=int('error' in v)
                if 'block' in v:self.blocks[v['block']]=v
    def record(self,row):
        with self.journal.open('a') as f:f.write(json.dumps(row,separators=(',',':'))+'\n')
    def block(self,i):
        for attempt in range(3):
            try:return self._block_once(i)
            except (urllib.error.URLError,TimeoutError,ConnectionError,http.client.IncompleteRead):
                if attempt==2:raise
    def _block_once(self,i):
        with self.lock:guard=self.guards.setdefault(i,threading.Lock())
        with guard:
            p=self.path/f'{i:06d}.bin'
            if i in self.blocks and p.exists():return p.read_bytes()
            lo=i*BLOCK;hi=min(self.size,lo+BLOCK)-1;needed=hi-lo+1
            with self.lock:
                if self.transferred+self.reserved+needed>self.cap:raise RuntimeError('Regional phyloP transfer would exceed the authorized download cap')
                self.reserved+=needed
            downloaded=0
            try:
                req=urllib.request.Request(self.url,headers={'Range':f'bytes={lo}-{hi}','Accept-Encoding':'identity'})
                with urllib.request.urlopen(req,timeout=120) as r:
                    if r.status!=206 or r.headers.get('Content-Range')!=f'bytes {lo}-{hi}/{self.size}':raise RuntimeError('Server did not honor the bounded HTTP range')
                    data=r.read(needed+1);downloaded=len(data)
                if downloaded!=needed:raise RuntimeError('Truncated regional bigWig block')
                row=dict(block=i,bytes=needed,downloaded_bytes=downloaded,sha256=hashlib.sha256(data).hexdigest())
                p.write_bytes(data)
                with self.lock:
                    self.reserved-=needed;self.transferred+=downloaded;self.blocks[i]=row;self.record(row)
                return data
            except Exception as e:
                with self.lock:
                    # Count a full block conservatively when a failed read cannot
                    # report its partial transfer, so retries cannot evade the cap.
                    charged=downloaded or needed
                    self.reserved-=needed;self.transferred+=charged;self.failures+=1;self.record(dict(downloaded_bytes=charged,error=str(e)[:200],offset=lo,conservative_upper_bound=not bool(downloaded)))
                raise
    def read(self,lo,hi):
        assert 0<=lo<=hi<self.size
        return b''.join(self.block(i) for i in range(lo//BLOCK,hi//BLOCK+1))[lo%BLOCK:lo%BLOCK+hi-lo+1]
    def manifest(self):
        return dict(url=self.url,remote_bytes=self.size,block_size=BLOCK,phyloP_downloaded_bytes=self.transferred,annotation_downloaded_bytes=self.info['annotation_bytes'],total_genomic_downloaded_bytes=self.transferred+self.info['annotation_bytes'],download_cap_bytes=self.info['download_cap_bytes'],n_cached_blocks=len(self.blocks),failed_requests=self.failures,transfer_accounting='body bytes plus conservative full-block allowance for any failed read with unknown partial bytes',blocks={str(i):dict(bytes=r['bytes'],sha256=r['sha256']) for i,r in sorted(self.blocks.items())})

def proxy(cache):
    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version='HTTP/1.1'
        def log_message(self,*args):pass
        def do_HEAD(self):
            self.send_response(200);self.send_header('Content-Length',str(cache.size));self.send_header('Accept-Ranges','bytes');self.end_headers()
        def do_GET(self):
            m=re.fullmatch(r'bytes=(\d+)-(\d*)',self.headers.get('Range',''))
            if not m:self.send_error(416,'Bounded byte ranges required');return
            lo=int(m[1]);hi=min(cache.size-1,int(m[2]) if m[2] else lo+BLOCK-1)
            try:
                data=cache.read(lo,hi)
                self.send_response(206);self.send_header('Content-Length',str(len(data)));self.send_header('Content-Range',f'bytes {lo}-{hi}/{cache.size}');self.send_header('Accept-Ranges','bytes');self.end_headers();self.wfile.write(data)
            except (BrokenPipeError,ConnectionResetError):pass
            except Exception as e:
                (cache.path/'last_error.txt').write_text(str(e));self.send_error(503,str(e))
    server=http.server.ThreadingHTTPServer(('127.0.0.1',0),Handler)
    process=multiprocessing.get_context('fork').Process(target=server.serve_forever,daemon=True);process.start()
    return server,process

def plan_and_prefetch():
    cache=RangeCache()
    transferred_before_index=cache.transferred
    def unpack(fmt,off):return struct.unpack(fmt,cache.read(off,off+struct.calcsize(fmt)-1))
    h=unpack('<IHHQQQHHQQIQ',0);assert h[0]==0x888ffc26
    ct,ix=h[3],h[5];ch=unpack('<IIIIQQ',ct);assert ch[0]==0x78ca8c91 and ch[3]==8
    chroms={}
    def tree(off):
        leaf,_,n=unpack('<BBH',off);pos=off+4
        for _ in range(n):
            name=cache.read(pos,pos+ch[2]-1).split(b'\x00')[0].decode();pos+=ch[2]
            if leaf:
                cid,size=unpack('<II',pos);pos+=8;chroms[name]=(cid,size)
            else:
                child,=unpack('<Q',pos);pos+=8;tree(child)
    tree(ct+32)
    spans=[]
    for line in (EXP/'merged_scoring_spans.bed').read_text().splitlines():
        c,s,e=line.split('\t')
        if c in chroms:spans.append(((chroms[c][0],int(s)),(chroms[c][0],int(e))))
    spans.sort();starts=[x[0] for x in spans];ends=[x[1] for x in spans]
    assert all(ends[i]<=starts[i+1] for i in range(len(spans)-1))
    def intersects(sc,sb,ec,eb):
        i=bisect.bisect_right(ends,(sc,sb));return i<len(starts) and starts[i]<(ec,eb)
    ih=unpack('<IIQIIIIQII',ix);assert ih[0]==0x2468ace0
    ranges=[];nodes=0
    def walk(off):
        nonlocal nodes
        leaf,_,n=unpack('<BBH',off);width=32 if leaf else 24;pos=off+4;raw=cache.read(pos,pos+n*width-1);nodes+=1
        if nodes%1000==0:print('Spatial index nodes read:',nodes,flush=True)
        for i in range(n):
            v=struct.unpack_from('<IIIIQQ' if leaf else '<IIIIQ',raw,i*width)
            if intersects(*v[:4]):
                if leaf:ranges.append((v[4],v[4]+v[5]-1))
                else:walk(v[4])
    walk(ix+48)
    (EXP/"sections.json").write_text(json.dumps(dict(chroms=chroms,ranges=ranges,compressed=bool(h[-2]))))
    blocks=sorted({i for lo,hi in ranges for i in range(lo//BLOCK,hi//BLOCK+1)})
    missing=[i for i in blocks if i not in cache.blocks]
    additional=sum(min(BLOCK,cache.size-i*BLOCK) for i in missing)
    plan=dict(compressed_data_sections=len(ranges),required_cache_blocks=len(blocks),cached_transfer_bytes_before_prefetch=cache.transferred,new_index_download_bytes=cache.transferred-transferred_before_index,additional_bytes=additional,projected_total_genomic_download_bytes=cache.transferred+additional+cache.info['annotation_bytes'],download_cap_bytes=cache.info['download_cap_bytes'],block_size=BLOCK,merged_scoring_spans=len(spans))
    (OUT/'metadata/regional_transfer_plan.json').write_text(json.dumps(plan,indent=2)+'\n');print(json.dumps(plan,indent=2),flush=True)
    if cache.transferred+additional>cache.cap:raise RuntimeError('Required regional download exceeds cap; do not fetch data blocks')
    def prefetch(i):
        cache.block(i)
        # Do not retain every 128-kB payload inside completed Future objects.
        return None
    if os.environ.get("DEPTH_PLAN_ONLY"):return
    with ThreadPoolExecutor(max_workers=12) as pool:
        jobs={pool.submit(prefetch,i):i for i in missing};failed=[]
        for n,job in enumerate(as_completed(jobs),1):
            try:job.result()
            except Exception as e:
                failed.append(jobs[job]);print('Range request will be retried:',jobs[job],str(e)[:120],flush=True)
            if n%500==0 or n==len(jobs):print('Prefetched',n,'/',len(jobs),'blocks;',cache.transferred,'phyloP bytes',flush=True)
    for i in failed:cache.block(i)
    (OUT/'metadata/phylop_range_manifest.json').write_text(json.dumps(cache.manifest(),indent=2)+'\n')

def main():
    require_batch()
    if not LOCAL:raise RuntimeError('This bounded network reader is for the authorized local continuation')
    plan_and_prefetch()
if __name__=='__main__':main()
