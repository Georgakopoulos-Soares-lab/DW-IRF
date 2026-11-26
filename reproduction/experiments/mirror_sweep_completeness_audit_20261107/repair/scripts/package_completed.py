"""Package certified retained tables and small per-D repair evidence for reproduction."""
import os
from pathlib import Path
import json,tarfile,shutil,hashlib
ROOT=Path(str(Path(os.environ.get('DWIRF_SCRATCH_ROOT', 'results/scratch')) / 'experiments/t2t_mirror_repeat_full_genome_arm1k_20260831'))
REPAIR=ROOT/'repair_missing_d_values'
def main():
    cert=json.loads((REPAIR/'completion_certificate.json').read_text());assert cert['status']=='COMPLETE' and cert['missing_D_values']==cert['failed_D_values']==0
    target=REPAIR/'retained_complete_catalogue.tar.gz'
    with tarfile.open(target,'w:gz') as tf:
        for row in cert['rows']:
            p=ROOT/'mirror'/row['chrom']/'tables/all_arm1000_contained_filtered_compact.tsv'
            assert hashlib.sha256(p.read_bytes()).hexdigest()==row['catalogue_sha256']
            tf.add(p,arcname=str(p.relative_to(ROOT)))
    with tarfile.open(REPAIR/'per_D_evidence.tar.gz','w:gz') as tf:
        for row in cert['repair_runs']:
            task=str(row['task_id']).removeprefix('repair_');rd=REPAIR/f'task_{task}/runs/D{row["D"]}_W1200'
            for name in ['run_metadata.json','dw_irf_metadata.json','parsed_calls.tsv','parsed_call_count.txt','command.sh','dw_irf_parameters.txt']:
                p=rd/name
                if p.exists():tf.add(p,arcname=str(p.relative_to(REPAIR)))
    print(json.dumps(dict(catalogue_bytes=target.stat().st_size,catalogue_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),certified_D_values=cert['successful_D_values'],additional_raw_calls=cert['additional_raw_repair_calls']),indent=2))
if __name__=='__main__':main()
