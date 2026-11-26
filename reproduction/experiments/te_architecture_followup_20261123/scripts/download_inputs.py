"""Retrieve only the pinned processed CHM13 inverted-pair data and small source files."""
import hashlib,json,urllib.request,urllib.parse
from common import EXP
REPOSITORY='MendelianGenomicsLIIGH/Genome-wide-maps-intrachromosomal-repeats-in-three-human-genome-assemblies'
COMMIT='c1d7997a44391664a3b62c337b2abd707501e464'
FILES=[('data/LastZ_repeats_datasets/T2T_inverted_repeats.txt','data/T2T_inverted_repeats.txt','c22037b80c955a8f6b0c3e6b85bcd3ed4fb05f9c08de4294b38ed18066d5f6e2')]
FILES.append(('data/Repeat_annotation/T2T_inverted_repeat_type.bed','config/T2T_repeat_annotation.lfs',None))
for source,destination in [('README.md','README.md'),('code/2Bed.R','2Bed.R'),('code/Modify_lastz_output.R','Modify_lastz_output.R'),('code/consolidation.R','consolidation.R'),('code/LastZ/T2T-CHM13/Inverted repeats/chr21-X.sge','source_chr21-X.sge')]:FILES.append((source,f'config/{destination}',None))
manifest=[]
for source,destination,expected in FILES:
    host='media.githubusercontent.com/media' if source.endswith('T2T_inverted_repeats.txt') else 'raw.githubusercontent.com'
    url=f'https://{host}/{REPOSITORY}/{COMMIT}/{urllib.parse.quote(source)}'
    target=EXP/destination
    if not target.exists():
        with urllib.request.urlopen(url,timeout=60) as response,target.with_suffix('.download').open('wb') as h:
            while block:=response.read(1024*1024):h.write(block)
        target.with_suffix('.download').rename(target)
    digest=hashlib.sha256(target.read_bytes()).hexdigest()
    if expected:assert digest==expected
    manifest.append(dict(source_repository_commit=COMMIT,url=url,path=destination,bytes=target.stat().st_size,sha256=digest))
(EXP/'config/external_input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
preview=EXP/'config/T2T_repeat_annotation.first4096.txt'
preview_url=f'https://media.githubusercontent.com/media/{REPOSITORY}/{COMMIT}/data/Repeat_annotation/T2T_inverted_repeat_type.bed'
if not preview.exists():
    request=urllib.request.Request(preview_url,headers={'Range':'bytes=0-4095'})
    with urllib.request.urlopen(request,timeout=60) as response:
        preview.write_bytes(response.read(4096))
manifest.append(dict(source_repository_commit=COMMIT,url=preview_url,path=str(preview.relative_to(EXP)),bytes=preview.stat().st_size,sha256=hashlib.sha256(preview.read_bytes()).hexdigest(),requested_range='bytes 0–4095; preview only'))
(EXP/'config/external_input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
