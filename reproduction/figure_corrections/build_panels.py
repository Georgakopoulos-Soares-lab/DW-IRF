"""Render corrected panels by rerunning selected cells of the original notebooks."""
import argparse
import json
import os
from pathlib import Path
import sys
import tempfile
import textwrap

os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'dw-irf-original-plot-fonts'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

from notebook_edits import EDITS, replace

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
OUT=HERE/'generated'
PANELS=OUT/'panels'
NOTEBOOKS=OUT/'notebooks'
SRC={}
COLORS={'red':'#C42129D7','teal':'#1B7F79','ink':'#222222'}

def export(fig, panel, source):
    for ext in ['pdf','svg','png']:
        with matplotlib.rc_context({'pdf.fonttype':42,'svg.fonttype':'none'}):
            fig.savefig(PANELS/f'{panel}.{ext}', dpi=600, bbox_inches='tight', pad_inches=.10, facecolor='white')
    plt.close(fig)
    SRC[panel]=source

def cell(notebook, index):
    return ''.join(notebook['cells'][index]['source'])

class OriginalNotebook:
    def __init__(self, analysis, scratch):
        self.analysis=analysis
        self.source=ROOT/'paper_data'/analysis/'plot.ipynb'
        self.notebook=json.loads(self.source.read_text())
        self.scratch=scratch/analysis
        self.scratch.mkdir()
        self.env={'__name__':'__main__'}
        self.saved=[]
        self.run(1)
        self.run_source('Paths',textwrap.dedent(f'''\
            research = Path.cwd()
            if research.name == "notebooks":
                research = research.parents[1]
            elif research.name == "figure_corrections":
                research = research.parent
            if (research / "reproduction" / "paper_data").is_dir():
                research = research / "reproduction"
            ROOT = research / "paper_data" / "{analysis}"
            DATA = ROOT / "data"
            OUT = research / "figure_corrections" / "output" / "notebook_renders" / "{analysis}"
            OUT.mkdir(parents=True, exist_ok=True)
            '''), execute=False)
        self.env.update(ROOT=self.source.parent, DATA=self.source.parent/'data', OUT=self.scratch)

    def run_source(self, title, source, execute=True):
        self.saved.extend([
            {'cell_type':'markdown','metadata':{},'source':[title]},
            {'cell_type':'code','metadata':{},'source':source.splitlines(keepends=True),'execution_count':None,'outputs':[]},
        ])
        if execute:
            exec(compile(source, f'{self.source.name}:{self.analysis}:{title}', 'exec'), self.env)

    def run(self, i, transform=None):
        code=EDITS.get(self.analysis, lambda _,c:c)(i,cell(self.notebook,i))
        if transform:
            code=transform(code)
        self.run_source(f'Original {self.analysis}/plot.ipynb cell {i}',code)

    def panel(self, i, name, transform=None):
        self.run(i,transform)
        export(self.env['fig'],name,f'paper_data/{self.analysis}/plot.ipynb · cell {i}')

    def finish(self):
        for i,x in enumerate(self.saved):
            x['id']=f'plot-cell-{i+1}'
        n={'nbformat':4,'nbformat_minor':5,'metadata':self.notebook['metadata'],'cells':self.saved}
        (NOTEBOOKS/f'{self.analysis}.ipynb').write_text(json.dumps(n,indent=2)+'\n')

def original_notebooks(scratch):
    with matplotlib.rc_context():
        n=OriginalNotebook('benchmark',scratch)
        n.run(2,lambda code:code[code.index('DATA_FILES'):])
        for i in [3,4]:
            n.run(i)
        for i,p in [(5,'1b-runtime'),(6,'1b-memory'),(7,'1b-speedup'),(8,'1b-workers')]:
            n.panel(i,p)
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('curated_chry',scratch)
        for i in [3,4]:
            n.run(i)
        n.panel(6,'1c')
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('ir_coverage',scratch)
        for i in [3,4,5]:
            n.run(i)
        for i,p in [(6,'2a'),(8,'2b'),(9,'2c')]:
            n.panel(i,p)
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('ir_catalog',scratch)
        for i in [3,4]:
            n.run(i)
        n.panel(5,'2d')
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('ir_context',scratch)
        for i in [3,4,5]:
            n.run(i)
        n.panel(8,'2e')
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('tcga_snv',scratch)
        for i in [3,4]:
            n.run(i)
        n.panel(6,'3a')
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('tcga_cna',scratch)
        for i in [3,4,6]:
            n.run(i)
        for i,p in [(8,'3b-enrichment'),(7,'3b-rates'),(9,'3c')]:
            n.panel(i,p)
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('tcga_sv',scratch)
        for i in [3,4,5]:
            n.run(i)
        n.panel(6,'3d')
        n.run(9,lambda c:c.split('# Median homologous offset')[0])
        n.panel(10,'3e')
        n.panel(12,'3f')
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('hprc_snv',scratch)
        for i in [3,4,5]:
            n.run(i)
        for i,p in [(11,'4a'),(7,'4b'),(13,'4c')]:
            n.panel(i,p)
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('hprc_inversions',scratch)
        for i in [3,4,5]:
            n.run(i)
        for i,p in [(9,'4d-enrichment'),(7,'4d-rates'),(13,'4e')]:
            n.panel(i,p)
        n.finish()
    with matplotlib.rc_context():
        n=OriginalNotebook('paired_ir_geometry',scratch)
        for i in [3,4]:
            n.run(i)
        for i,p in [(6,'4f'),(8,'4g')]:
            n.panel(i,p)
        n.finish()

def original_artwork(artwork):
    # Crops exclude adjacent chart panels. Pixels within the retained artwork are untouched.
    crops={
        '1a':(4,(16,20,1401,1145)),
        '3b-art':(7,(715,830,1414,932)),
        '3d-art':(7,(716,1345,1414,1449)),
        '3e-art':(7,(109,1917,669,2031)),
        '4d-art':(9,(102,1150,718,1240)),
        '5a':(8,(0,12,1418,652)),
        '5b-C004':(8,(0,666,1418,1095)),
        '5b-C022':(8,(0,1100,1418,1538)),
        '5b-C034':(8,(0,1540,1418,2048)),
    }
    for panel,(n,box) in crops.items():
        image=artwork/f'image{n}.png'
        with Image.open(image) as src:
            src.crop(box).save(PANELS/f'{panel}.png')
        SRC[panel]=f'Manuscript original image{n}.png · retained pixels {box}'
    SRC['5a']+=' · quantitative source paper_data/primate_comparison/plot.ipynb cell 12'
    for panel in ['5b-C004','5b-C022','5b-C034']:
        SRC[panel]+=' · quantitative source paper_data/primate_case_study/plot.ipynb'

def shared_panels():
    prior=ROOT/'publication_figures'
    oldpath=sys.path[:]
    sys.path.insert(0,str(prior))
    try:
        from main import mirrors
        with matplotlib.rc_context():
            f=mirrors(45,58)
            a,b=f.axes
            f.delaxes(b)
            f.set_size_inches(3.50,1.38)
            a.set_position([.14,.27,.81,.54])
            a.set_xlabel('Genome-wide arm union (Mb)',fontsize=8.5,labelpad=2)
            a.tick_params(labelsize=8,length=3,pad=2)
            for bar,col in zip(a.patches,[COLORS['red'],COLORS['teal']]):
                bar.set_facecolor(col)
            for chart_text in a.texts:
                if chart_text.get_text()=='1.44':
                    chart_text.set_color(COLORS['teal'])
            ir,mirror=(bar.get_x()+bar.get_width() for bar in a.patches)
            heading=f.texts[0]
            heading.set_position((.14,.98))
            heading.set_text(f'Inverted vs mirror ({ir/mirror:.0f}×)')
            heading.set_fontsize(9)
            export(f,'2c-inset','publication_figures/main.py · genome-wide IR vs mirror comparison')
    finally:
        sys.path[:]=oldpath

def build(artwork):
    missing = [str(artwork/f'image{n}.png') for n in (4, 7, 8, 9)
               if not (artwork/f'image{n}.png').is_file()]
    if missing:
        raise SystemExit("Missing original artwork: " + ", ".join(missing))
    for directory in [PANELS,NOTEBOOKS]:
        directory.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='dw-irf-corrected-cells-') as work:
        scratch=Path(work)
        original_notebooks(scratch)
        original_artwork(artwork)
        shared_panels()
    (OUT/'sources.json').write_text(json.dumps(SRC,indent=2,ensure_ascii=False)+'\n')
    print(f'{len(SRC)} independent source-backed panels')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--artwork-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()
    OUT = args.output.resolve()
    PANELS = OUT/'panels'
    NOTEBOOKS = OUT/'notebooks'
    build(args.artwork_dir)
