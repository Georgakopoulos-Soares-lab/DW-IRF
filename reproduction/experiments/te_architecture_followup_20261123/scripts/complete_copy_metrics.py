"""Add all-L1 copy/tract measurements once per distinct physical arm coordinate."""
import subprocess
import gzip
import pandas as pd
from common import EXP,SIZES,table
import duckdb
con=duckdb.connect();con.execute("SET memory_limit='1GB'");con.execute('SET threads=1');con.execute('SET preserve_insertion_order=false')
con.execute(f"SET temp_directory='{EXP}/data/copy_metrics_spill'")
folder=EXP/'data/all_l1_copy_metric_tables';folder.mkdir(exist_ok=True)
for chrom in SIZES:
    out=folder/f'{chrom}.tsv'
    if out.exists():continue
    reader=con.execute(f"SELECT DISTINCT start,\"end\" FROM read_parquet('{EXP}/results/l1_subfamily_arm_lengths.parquet') WHERE chrom=?",[chrom]).fetch_record_batch(100000)
    with out.open('w') as h:
        p=subprocess.Popen([str(EXP/'data/all_l1_copy_metrics'),str(EXP/f'data/repeat_blocks/{chrom}.tsv')],stdin=subprocess.PIPE,stdout=h,text=True)
        for batch in reader:
            frame=batch.to_pandas()
            frame.to_csv(p.stdin,sep='\t',header=False,index=False)
        p.stdin.close();assert p.wait()==0
    print(chrom,flush=True)
con.execute(f"CREATE VIEW all_copy AS SELECT regexp_extract(filename,'(chr[^/]+)\\.tsv$',1) AS chrom,* EXCLUDE(filename) FROM read_csv_auto('{folder}/*.tsv',delim='\\t',header=true,filename=true)")
con.execute(f"COPY all_copy TO '{EXP}/results/l1_all_copy_metrics.parquet' (FORMAT PARQUET,COMPRESSION ZSTD)")
# Validate against previously calculated all-L1 unique-base coverage.
check=con.execute(f"""SELECT count(*) FROM read_parquet('{EXP}/results/l1_subfamily_arm_lengths.parquet') a
    LEFT JOIN all_copy m USING(chrom,start,\"end\") WHERE m.any_l1_copy_count IS NULL OR m.any_l1_max_copy_bp>a.all_l1_bp OR m.any_l1_max_contiguous_bp>a.all_l1_bp""").fetchone()[0]
assert check==0
summary=con.execute(f"""SELECT subfamily,count(*) AS arm_occurrences,avg(any_l1_copy_count) AS mean_any_l1_copy_count,
    median(any_l1_copy_count) AS median_any_l1_copy_count,median(any_l1_max_copy_bp) AS median_any_l1_max_copy_bp,
    median(any_l1_max_tract_bp) AS median_any_l1_max_tract_bp,median(any_l1_max_contiguous_bp) AS median_any_l1_max_contiguous_bp
    FROM read_parquet('{EXP}/results/l1_subfamily_arm_lengths.parquet') a JOIN all_copy USING(chrom,start,\"end\") GROUP BY subfamily""").df()
table(summary,'l1_all_copy_metrics_summary')
