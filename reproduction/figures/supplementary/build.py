"""Build the supplementary vector masters, standalone panels and 600 dpi previews."""
import argparse
import io
import json
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

from pypdf import PdfReader, PdfWriter, Transformation

from panels import (
    APES_HEATMAP_WIDTHS_MM, APES_PANEL_WIDTH_MM, FONT, HERE, NEAR_BLACK, fig, plt,
    render_panels, titled_panel,
)

sys.path.insert(0, str(HERE.parent))
from main import assemble

OUT = HERE.parents[2] / 'results/figures/supplementary'
PT = assemble.PT
SVG_TAG = f'{{{assemble.SVG}}}'

# Figure width, height and panel positions (left, top, width) in mm.
LAYOUTS = {
    'Figure_S1': (180, 269, [
        ('S1A', 3, 2, 174), ('S1B', 3, 95, 174), ('S1C', 3, 207, 174),
    ]),
    'Figure_S2': (180, 205, [
        ('S2A', 3, 2, 79), ('S2B', 83, 2, 94), ('S2C', 83, 50, 94),
        ('S2D', 3, 98, 174),
    ]),
    'Figure_S3': (180, 171, [
        ('S3A', 3, 2, 86), ('S3B', 91, 2, 86), ('S3C', 3, 55, 174),
        ('S3D', 3, 108, 112), ('S3E', 116, 108, 60),
    ]),
    'Figure_S4': (180, 129, [
        ('S4A', 3, 2, 86), ('S4B', 91, 2, 86),
        ('S4C', 3, 70, 174),
    ]),
    'Figure_S5': (165.1, 228.6, [
        ('S5A', 3, 2.5, APES_PANEL_WIDTH_MM),
        ('S5B', 3, 170.5, APES_HEATMAP_WIDTHS_MM['S5B']),
        ('S5C', 90, 170.5, APES_HEATMAP_WIDTHS_MM['S5C']),
    ]),
}


def png(pdf):
    subprocess.run(['pdftoppm', '-r', '600', '-png', '-singlefile', str(pdf),
                    str(pdf.with_suffix(''))], check=True)


def svg_page(w, h):
    svg = ET.Element(f'{SVG_TAG}svg', {'width': f'{w}mm', 'height': f'{h}mm',
                     'viewBox': f'0 0 {w * PT} {h * PT}'})
    ET.SubElement(svg, f'{SVG_TAG}rect', {'width': '100%', 'height': '100%', 'fill': 'white'})
    return svg


def render_ape_chromosomes(panels):
    asset = HERE/'assets/ape_chromosome_coverage'
    source = PdfReader(asset.with_suffix('.pdf')).pages[0]
    w, h, top = APES_PANEL_WIDTH_MM, 166.5, 7
    scale = w * PT / float(source.mediabox.width)
    plot_height = float(source.mediabox.height) * scale
    assert top + plot_height / PT <= h

    writer = PdfWriter()
    page = writer.add_blank_page(w * PT, h * PT)
    page.merge_transformed_page(source, Transformation().scale(scale)
                                .translate(0, (h - top) * PT - plot_height))
    heading = 'IR-arm coverage by chromosome'
    title = titled_panel(w, h, heading)
    buf = io.BytesIO()
    title.savefig(buf, format='pdf', transparent=True)
    plt.close(title)
    page.merge_page(PdfReader(buf).pages[0])
    writer.write(panels/'S5A.pdf')

    svg = svg_page(w, h)
    chart = ET.parse(asset.with_suffix('.svg')).getroot()
    chart.attrib.update(x='0', y=str(top * PT), width=str(w * PT), height=str(plot_height))
    svg.append(chart)
    element = ET.SubElement(svg, f'{SVG_TAG}text', {
        'x': str(8 * PT), 'y': str(1.5 * PT + 7.5), 'font-size': '8',
        'font-family': FONT, 'font-weight': 'bold', 'fill': NEAR_BLACK,
    })
    element.text = heading
    ET.ElementTree(svg).write(panels/'S5A.svg', encoding='utf-8', xml_declaration=True)


def build(out):
    panel_dir = out / 'panels'
    figure_dir = out / 'figures'
    panel_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)
    assemble.PANELS = panel_dir
    render_panels(panel_dir)
    render_ape_chromosomes(panel_dir)
    for panel, *_ in (slot for _, _, slots in LAYOUTS.values() for slot in slots):
        png(panel_dir / f'{panel}.pdf')

    preview = PdfWriter()
    manifest = {}
    for name, (width, height, slots) in LAYOUTS.items():
        writer = PdfWriter()
        page = writer.add_blank_page(width * PT, height * PT)
        svg = svg_page(width, height)
        labels = fig(width, height)
        panels = []
        for panel, x, y, w in slots:
            source = PdfReader(panel_dir / f'{panel}.pdf').pages[0]
            scale = w * PT / float(source.mediabox.width)
            h = float(source.mediabox.height) * scale / PT
            assert x + w <= width and y + h <= height, (panel, x, y, w, h)
            placement = Transformation().scale(scale).translate(x * PT, (height - y - h) * PT)
            page.merge_transformed_page(source, placement)
            assemble.embed_svg(svg, panel, x, y, w, h)
            letter = f'{panel[-1]})' if panel[-1].isupper() else ''
            lx, ly = x + .6, y + 1
            if letter:
                labels.text(lx / width, 1 - ly / height, letter, va='top', fontsize=9,
                            fontweight='bold', fontfamily='DejaVu Sans', color=NEAR_BLACK)
                elem = ET.SubElement(svg, f'{SVG_TAG}text', {
                    'x': str(lx * PT), 'y': str(ly * PT + 8),
                    'font-size': '9', 'font-weight': 'bold',
                    'font-family': 'DejaVu Sans', 'fill': NEAR_BLACK})
                elem.text = letter
            panels.append(dict(id=panel, letter=letter, x_mm=x, y_mm=y, width_mm=w, height_mm=h,
                               letter_x_mm=lx, letter_y_mm=ly, png=f'panels/{panel}.png'))

        buf = io.BytesIO()
        labels.savefig(buf, format='pdf', transparent=True)
        plt.close(labels)
        page.merge_page(PdfReader(buf).pages[0])
        pdf = figure_dir / f'{name}.pdf'
        writer.write(pdf)
        ET.ElementTree(svg).write(figure_dir / f'{name}.svg', encoding='utf-8', xml_declaration=True)
        png(pdf)
        preview.append(pdf, outline_item=name.replace('_', ' '))
        manifest[name] = dict(width_mm=width, height_mm=height, panels=panels)

    preview.write(out / 'DW-IRF_supplementary_preview.pdf')
    (out / 'layout.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    build(parser.parse_args().output.resolve())
