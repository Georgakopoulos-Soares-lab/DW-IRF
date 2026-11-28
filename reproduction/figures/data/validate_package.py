#!/usr/bin/env python3
"""Validate the structure and raster quality of every completed paper bundle."""

from pathlib import Path
import csv
from PIL import Image

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "package_validation.tsv"


def main() -> None:
    rows = []
    for bundle in sorted(
        path for path in ROOT.iterdir()
        if path.is_dir() and not path.name.startswith(".") and not path.name.startswith("__")
    ):
        plot_dir = bundle / "plots"
        pngs = sorted(plot_dir.glob("*.png"))
        pdfs = sorted(plot_dir.glob("*.pdf"))
        png_stems = {path.stem for path in pngs}
        pdf_stems = {path.stem for path in pdfs}
        dpi_values = []
        for png in pngs:
            with Image.open(png) as image:
                dpi = image.info.get("dpi", (0, 0))
                dpi_values.append(min(float(dpi[0]), float(dpi[1])))
        checks = {
            "has_summary": any((bundle / name).is_file() for name in ("summary.md", "README.md")),
            "has_plot_script": (bundle / "plot.py").exists(),
            "has_plot_data": (bundle / "data").is_dir() and any((bundle / "data").iterdir()),
            "pdf_png_pairs_match": png_stems == pdf_stems and bool(pngs),
            "png_minimum_300_dpi": bool(dpi_values) and min(dpi_values) >= 299,
        }
        rows.append({
            "bundle": bundle.name,
            "data_files": sum(path.is_file() for path in (bundle / "data").glob("**/*")) if (bundle / "data").is_dir() else 0,
            "plot_pairs": len(png_stems & pdf_stems),
            "minimum_png_dpi": f"{min(dpi_values):.3f}" if dpi_values else "NA",
            "status": "PASS" if all(checks.values()) else "FAIL",
            "detail": "; ".join(f"{name}={value}" for name, value in checks.items()),
        })
    with OUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    if any(row["status"] != "PASS" for row in rows):
        raise SystemExit("Paper package validation failed; see package_validation.tsv")


if __name__ == "__main__":
    main()
