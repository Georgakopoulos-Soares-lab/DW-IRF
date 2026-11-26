"""Read the intact author workbook with the bundled read-only Excel reader."""
import sys
sys.dont_write_bytecode=True
from settings import *
import csv,json,math,zipfile,hashlib
from openpyxl import load_workbook

def main():
    path=EXP/'data/gene_age_source_stein_hoshen_2021.xlsx'
    if not path.exists():
        with zipfile.ZipFile(EXP/'data/stein_hoshen_2021_supplement.zip') as z:path.write_bytes(z.read('TABLE S2_HUMAN full PIVOT.xlsx'))
    workbook=load_workbook(path,read_only=True,data_only=True);sheet=workbook['FULL DATA with pivot']
    rows=[]
    for index,values in enumerate(sheet.iter_rows(min_row=2,max_col=3,values_only=True),2):
        symbol,age,chrom=values
        if symbol is None and age is None:continue
        if not isinstance(symbol,str):raise ValueError((index,values))
        try:rank=float(age);assert math.isfinite(rank) and 1<=rank<=19.2;label=format(rank,'.6g')
        except (TypeError,ValueError,AssertionError):rank=None;label=''
        rows.append(dict(source_row=index,source_gene_symbol=symbol,source_age_cell_value=str(age) if age is not None else '',source_age_cell_type=type(age).__name__,source_age_label=label,source_age_rank=rank,source_chromosome=str(chrom),source_assignment_status='assigned' if rank is not None else 'missing_age'))
    workbook.close()
    with (EXP/'data/gene_age_source.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    (EXP/'metadata/source_extraction.json').write_text(json.dumps(dict(source_workbook=str(path),sheet='FULL DATA with pivot',columns='A=HGNC symbol, B=modal phylostratum, C=historical chromosome',data_rows=len(rows),age_assigned_rows=sum(r['source_assignment_status']=='assigned' for r in rows),missing_age_rows=sum(r['source_assignment_status']=='missing_age' for r in rows),unique_source_symbols=len({r['source_gene_symbol']for r in rows}),numeric_age_strings_parsed=True,original_age_cell_values_retained=True,source_workbook_modified=False,source_workbook_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),python_executable=sys.executable,reader='bundled Python openpyxl read_only=True, data_only=True; no workbook authoring'),indent=2)+'\n')
    print('Source rows',len(rows),'assigned',sum(r['source_assignment_status']=='assigned'for r in rows),flush=True)
if __name__=='__main__':main()
