"""Hash reproducibility inputs and clean only this experiment's verified regenerable intermediates."""
import hashlib,importlib.metadata,json,platform,shutil,subprocess,sys
from pathlib import Path
from common import EXP,ROOT,OLD,GEOM,SIZE,ARM,CS
import pandas as pd


def digest(path):
    sha=hashlib.sha256()
    with path.open('rb') as f:
        while chunk:=f.read(8*1024*1024):sha.update(chunk)
    return sha.hexdigest()

checks=pd.read_csv(EXP/'results/validation_checks.tsv',sep='\t')
assert checks.status.eq('PASS').all()
source_paths=[SIZE,ARM,CS,OLD/'subfamily_age_manifest.tsv',OLD/'results/copy_inventory.tsv.gz',OLD/'results/subfamily_arm_enrichment.tsv',OLD/'results/sequence_validated_pair_sample.tsv.gz',GEOM/'annotations/chm13v2.0_rmsk.bb',GEOM/'results/loci_80/locus80_collapse_summary.tsv',ROOT/'data/t2t_hs1/hs1.fa.gz']
source_paths+=sorted((GEOM/'results/loci_80/representatives_by_chrom').glob('*.tsv.gz'))
source_paths+=sorted((GEOM/'annotations/sedef_by_chrom').glob('*.sedef.blocks.bed'))
records=[]
for p in source_paths:
    records.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=digest(p)))
(EXP/'config/local_input_manifest.json').write_text(json.dumps(records,indent=2)+'\n')

previous_metadata=EXP/'config/run_metadata.json'
removed=json.loads(previous_metadata.read_text()).get('removed_regenerable_intermediates',[]) if previous_metadata.exists() else []
if '--cleanup' in sys.argv:
    for name in ['l1_subfamily_arm_lengths.parquet','l1_pair_occupancy.parquet','l1_all_copy_metrics.parquet']:
        assert (EXP/'results'/name).stat().st_size>0
    for folder in ['architecture','all_l1_copy_metric_tables','duckdb_spill','copy_metrics_spill']:
        p=EXP/'data'/folder
        if p.exists():
            removed.append(str(p.relative_to(EXP)));shutil.rmtree(p)
    for name in ['architecture.duckdb','architecture.duckdb.wal']:
        p=EXP/'data'/name
        if p.exists():removed.append(str(p.relative_to(EXP)));p.unlink()

versions={}
for name in ['numpy','pandas','scipy','matplotlib','edlib','pyarrow']:
    versions[name]=importlib.metadata.version(name)
versions['duckdb']='1.4.2 (experiment-local)'
versions['python']=sys.version
versions['minimap2']=subprocess.check_output(['minimap2','--version'],text=True).strip()
versions['compiler']=subprocess.check_output(['clang++','--version'],text=True).splitlines()[0]
code_hashes={str(p.relative_to(EXP)):digest(p) for p in sorted((EXP/'scripts').glob('*')) if p.is_file()}
outputs=[]
for directory in ['results','figures']:
    for p in sorted((EXP/directory).glob('*')):
        if p.is_file():outputs.append(dict(path=str(p.relative_to(EXP)),bytes=p.stat().st_size,sha256=digest(p)))
(EXP/'config/output_manifest.json').write_text(json.dumps(outputs,indent=2)+'\n')
logical=sum(p.stat().st_size for p in EXP.rglob('*') if p.is_file())
metadata=dict(experiment='te_architecture_followup_20261123',completion_date_client='2026-11-23',execution='local',remote_jobs=0,versions=versions,validation_checks_passed=len(checks),reported_peak_working_disk_GiB=5.4,final_logical_bytes=logical,removed_regenerable_intermediates=removed,large_genome_downloads=0,downloaded_processed_repeat_bytes=69976414,duckdb_wheel_download_bytes_approx=13700000,figures_pdf=len(list((EXP/'figures').glob('*.pdf'))),figures_png=len(list((EXP/'figures').glob('*.png'))))
metadata['analysis_scripts_sha256']=code_hashes
audit_metadata=EXP/'config/l1_sampling_audit_metadata.json'
if audit_metadata.exists():
    metadata['l1_sampling_audit']=json.loads(audit_metadata.read_text())
(EXP/'config/run_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
print(json.dumps(metadata,indent=2))
