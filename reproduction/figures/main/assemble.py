"""Assemble main manuscript figures and record the panel layout."""
import argparse
import base64
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'dw-irf-original-plot-fonts'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from pypdf import PdfReader, PdfWriter, Transformation

HERE=Path(__file__).resolve().parent
OUT=HERE.parents[2]/'results/figures/main'
PANELS=OUT/'panels'
FIGURES=OUT/'figures'
PT=72/25.4
SVG='http://www.w3.org/2000/svg'
XLINK='http://www.w3.org/1999/xlink'
ET.register_namespace('',SVG)
ET.register_namespace('xlink',XLINK)

# Panel rectangles are x, y, width, height in mm. The original reading order is retained.
LAYOUTS={
    'Figure_1': (180,246,[
        ('1a','A)',3,1,174,132),
        ('1b-runtime','B)',2,134,52,49), ('1b-speedup','',55,134,52,49),
        ('1b-memory','',2,185,52,49), ('1b-workers','',55,185,52,49),
        ('1c','C)',109,134,69,101),
    ]),
    'Figure_2': (180,241,[
        ('2a','A)',2,1,176,43), ('2b','B)',2,46,176,37),
        ('2c','C)',2,86,176,53), ('2c-inset','',21,91,59,22),
        ('2d','D)',2,141,176,53), ('2e','E)',2,196,176,43),
    ]),
    'Figure_3': (180,250,[
        ('3a','A)',2,1,77,107),
        ('3b-enrichment','B)',82,1,96,34), ('3b-rates','',82,37,96,59), ('3b-art','',91,96,86,13),
        ('3c','C)',2,111,84,57), ('3d','D)',88,111,90,51), ('3d-art','',92,162,85,13),
        ('3e','E)',2,177,87,55), ('3e-art','',9,233,73,15),
        ('3f','F)',91,177,87,71),
    ]),
    'Figure_4': (180,221,[
        ('4a','A)',2,2,96,49), ('4b','B)',99,2,32,49), ('4c','C)',132,2,46,49),
        ('4d-enrichment','D)',2,54,91,43), ('4d-rates','',2,98,91,48), ('4d-art','',7,147,86,13),
        ('4e','E)',95,54,83,106),
        ('4f','F)',2,163,116,55), ('4g','G)',120,163,58,55),
    ]),
    'Figure_5': (180,262,[
        ('5a','',1,1,178,82), ('5b-C004','',1,85,178,54),
        ('5b-C022','',1,141,178,55), ('5b-C034','',1,198,178,63),
    ]),
}

def fit(panel, slot, letter):
    x,y,w,h=slot
    if panel == '1a':
        # Leave room for the panel letter above the algorithm artwork.
        y += 5
        h -= 5
    if len(letter)>3:
        y+=6
        h-=6
    if panel in ('2a','2b','2c','2d','2e','3b-enrichment','S2b-spacer'):
        x+=3.5
        w-=3.5
    with Image.open(PANELS/f'{panel}.png') as im:
        ratio=im.width/im.height
    fw,fh=(w,w/ratio) if w/h<ratio else (h*ratio,h)
    bottom_aligned=panel in ('3e-art','3f')
    return x+(w-fw)/2,y+(h-fh if bottom_aligned else (h-fh)/2),fw,fh

def raster_page(png):
    with Image.open(png) as im:
        f=plt.figure(figsize=(im.width/100,im.height/100),dpi=100)
        f.figimage(np.asarray(im.convert('RGB')),xo=0,yo=0,origin='upper')
        buf=io.BytesIO()
        f.savefig(buf,format='pdf',dpi=100,bbox_inches=None,facecolor='white')
    plt.close(f)
    return PdfReader(buf).pages[0]

def embed_svg(root,panel,x,y,w,h):
    name=PANELS/f'{panel}.svg'
    if name.exists():
        child=ET.parse(name).getroot()
        stem=re.sub(r'\W','_',panel)
        names={e.get('id') for e in child.iter() if 'id' in e.attrib}
        for e in child.iter():
            for key,value in list(e.attrib.items()):
                if key=='id':
                    e.set(key,stem+'_'+value)
                else:
                    value=re.sub(r'url\(#([^)]+)\)',lambda m:f'url(#{stem}_{m[1]})' if m[1] in names else m[0],value)
                    if value.startswith('#') and value[1:] in names and key.endswith('href'):
                        value='#'+stem+'_'+value[1:]
                    e.set(key,value)
        child.attrib.update(x=str(x*PT),y=str(y*PT),width=str(w*PT),height=str(h*PT))
        root.append(child)
    else:
        encoded=base64.b64encode((PANELS/f'{panel}.png').read_bytes()).decode()
        ET.SubElement(root,f'{{{SVG}}}image',{'x':str(x*PT),'y':str(y*PT),'width':str(w*PT),
                                             'height':str(h*PT),f'{{{XLINK}}}href':f'data:image/png;base64,{encoded}'})

def build():
    rasterizer = shutil.which('pdftoppm')
    if rasterizer is None:
        raise SystemExit('Poppler pdftoppm is required to assemble the figures')
    FIGURES.mkdir(parents=True,exist_ok=True)
    sources=json.loads((OUT/'sources.json').read_text())
    manifest={}
    preview=PdfWriter()
    for name,(w,h,slots) in LAYOUTS.items():
        print(f'Assembling {name}',flush=True)
        writer=PdfWriter()
        page=writer.add_blank_page(w*PT,h*PT)
        svg=ET.Element(f'{{{SVG}}}svg',{'width':f'{w}mm','height':f'{h}mm','viewBox':f'0 0 {w*PT} {h*PT}'})
        ET.SubElement(svg,f'{{{SVG}}}rect',{'width':'100%','height':'100%','fill':'white'})
        letters=plt.figure(figsize=(w/25.4,h/25.4))
        manifest[name]={'width_mm':w,'height_mm':h,'panels':[]}
        for panel,letter,*slot in slots:
            x,y,pw,ph=fit(panel,slot,letter)
            src_file=PANELS/f'{panel}.pdf'
            src=PdfReader(src_file).pages[0] if src_file.exists() else raster_page(PANELS/f'{panel}.png')
            factor=min(pw*PT/float(src.mediabox.width),ph*PT/float(src.mediabox.height))
            y0=(h-y-ph)*PT+(ph*PT-float(src.mediabox.height)*factor)/2
            x0=x*PT+(pw*PT-float(src.mediabox.width)*factor)/2
            page.merge_transformed_page(src,Transformation().scale(factor).translate(x0,y0))
            embed_svg(svg,panel,x,y,pw,ph)
            lx,ly=slot[0]+.6,slot[1]+1
            if letter:
                font=9 if len(letter)<=3 else 9.5
                letters.text(lx/w,1-ly/h,letter,va='top',fontsize=font,fontweight='bold',
                             fontfamily='DejaVu Sans',color='#222222')
                elem=ET.SubElement(svg,f'{{{SVG}}}text',{'x':str(lx*PT),'y':str(ly*PT+font),
                                                         'font-size':str(font),'font-weight':'bold',
                                                         'font-family':'Arial','fill':'#222222'})
                elem.text=letter
            manifest[name]['panels'].append({'id':panel,'letter':letter,'x_mm':x,'y_mm':y,
                 'width_mm':pw,'height_mm':ph,'letter_x_mm':lx,'letter_y_mm':ly,
                 'png':f'panels/{panel}.png','sources':[sources[panel]]})
        buf=io.BytesIO()
        with matplotlib.rc_context({'pdf.fonttype':42}):
            letters.savefig(buf,format='pdf',transparent=True)
        plt.close(letters)
        page.merge_page(PdfReader(buf).pages[0])
        pdf=FIGURES/f'{name}.pdf'
        with pdf.open('wb') as stream:
            writer.write(stream)
        ET.ElementTree(svg).write(FIGURES/f'{name}.svg',encoding='utf-8',xml_declaration=True)
        prefix=FIGURES/name
        subprocess.run([rasterizer,'-r','600','-png','-singlefile',str(pdf),str(prefix)],check=True)
        preview.append(pdf,outline_item=name.replace('_',' '))
    preview.write(OUT/'DW-IRF_corrected_preview.pdf')
    (OUT/'layout.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    OUT = parser.parse_args().output.resolve()
    PANELS = OUT/'panels'
    FIGURES = OUT/'figures'
    build()
