# Catalogue data and conversion

The public catalogue deposit is available at DOI [10.5281/zenodo.24568340](https://doi.org/10.5281/zenodo.24568340). Zenodo lists CC BY 4.0 for the deposited catalogue files. [Record and downloads](https://zenodo.org/records/24568340) The deposit is organized by native assembly. Each archive contains a Zstandard-compressed native TSV, BED12 calls and BED3 arm union, along with chromosome bounds, search parameters, statistics and SHA-256 file checksums. CHM13 includes separate mirror-repeat and locus80 files.

Native call and representative coordinates are **1-based inclusive**. BED files are **0-based half-open**. Each BED12 feature has two blocks. The left block starts at `left_start - 1`, and the right starts at `right_start - 1`; the two inclusive ends become BED exclusive ends without changing their integer values. The feature span includes the spacer and the blocks exclude it. The BED score is the native percentage identity multiplied by ten, rounded to the nearest integer. The BED strand is `.` for paired repeats. The repeat type is identified by the filename; the historical mirror TSV also carries the literal orientation token `+/-`.

To reproduce coordinate exports on a downloaded assembly, first check the archive's SHA-256 manifest. Use C++17 and Zstandard. This example assumes the extracted CHM13 archive is the working directory and the converter is already built on your PATH.

```sh
c++ -std=c++17 -O3 reproduction/catalogues/export_catalogue.cpp -o export_catalogue
# From an extracted assembly directory, using the absolute path to the executable:
zstd -dc chm13v2_ir.native.tsv.zst |
  /path/to/export_catalogue chrom.sizes arms.merged.bed chromosome_summary.tsv 1000 '+/-' > calls.bed12
```

The converter requires a header and verifies native chromosome bounds, arm lengths, spacer length and orientation. It merges adjacent or overlapping arm intervals and reports per-chromosome calls, unique arm bases and the retained displacement range. It also supports the locus80 representative schema. The separate [original BED12 exporter](export_ir_catalog_bed12.py) documents the prior human archive conversion.
