"""Extract completed native hg38 calls, then choose phyloP-blind representatives."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import tarfile,shutil,subprocess,json,hashlib
from concurrent.futures import ThreadPoolExecutor
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,CHROMS,NATIVE,ARCHIVE,LOCAL,require_batch,file_hash
def main():
    require_batch()
    archive=ARCHIVE
    sources=EXP/'source_tables';sources.mkdir(parents=True,exist_ok=True);rep=EXP/'representatives';rep.mkdir(exist_ok=True)
    binary=EXP/'representatives_runner'
    subprocess.run(['clang++' if LOCAL else 'g++','-std=c++17','-O3',str(OUT/'scripts/representatives.cpp'),'-o',str(binary)],check=True)
    def run(c):
        subprocess.run([str(binary),str(sources/f'{c}.tsv'),str(OUT/'data/genes.tsv'),c,str(rep/f'{c}.tsv'),str(rep/f'{c}.same_gene.tsv'),str(rep/f'{c}.counts.tsv')],check=True)
    if LOCAL:
        # Bound disk usage to one chromosome's input/output at a time.
        seen=set()
        with tarfile.open(archive,'r|gz') as tf:
            for m in tf:
                if not m.name.endswith('/tables/all_arm1000_contained_filtered_compact.tsv'):continue
                c=m.name.split('/')[1]
                if c not in CHROMS:continue
                with (sources/f'{c}.tsv').open('wb') as f:shutil.copyfileobj(tf.extractfile(m),f)
                run(c);seen.add(c)
                (sources/f'{c}.tsv').unlink();(rep/f'{c}.tsv').unlink()
        assert seen==set(CHROMS)
    elif all((NATIVE/c/'tables/all_arm1000_contained_filtered_compact.tsv').exists() for c in CHROMS):
        for c in CHROMS:
            target=sources/f'{c}.tsv'
            if not target.exists():target.symlink_to(NATIVE/c/'tables/all_arm1000_contained_filtered_compact.tsv')
    elif not all((sources/f'{c}.tsv').exists() for c in CHROMS):
        with tarfile.open(archive,'r|gz') as tf:
            for m in tf:
                if m.name.endswith('/tables/all_arm1000_contained_filtered_compact.tsv'):
                    c=m.name.split('/')[1]
                    if c in CHROMS:
                        with (sources/f'{c}.tsv').open('wb') as f:shutil.copyfileobj(tf.extractfile(m),f)
    if not LOCAL:
        with ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(run,CHROMS))
    metadata=dict(assembly='GRCh38/hg38, chr1-22/X/Y',source_archive=str(archive),source_archive_sha256=file_hash(archive),native_table_root=str(NATIVE),source_catalogue='completed native hg38 retained DW-IRF calls; both arms >=1 kb',representative_rule='greedy descending alignment score, then descending total arm length, then lexical chr|raw_call_id; collapse only if BOTH corresponding arms each have >=80% reciprocal overlap with a retained representative',selection_uses=['alignment score','arm geometry','fixed call ID'],selection_does_not_use=['gene context','phyloP score','phyloP coverage'],source_coordinates='1-based inclusive',output_coordinates='0-based half-open; subtract 1 from each arm start; ends unchanged',spacer_definition='[left_end, right_start) in BED coordinates',residual_dependence='Representatives are not guaranteed independent: nested or partially overlapping architectures persist. Gene-block resampling and gene-balanced sensitivity are reported.',representative_files=str(rep))
    (OUT/'metadata/catalogue.json').write_text(json.dumps(metadata,indent=2)+'\n')
if __name__=='__main__':main()
