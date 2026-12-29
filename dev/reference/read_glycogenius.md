# Read GlycoGenius abundance tables

Imports peak or composition CSVs with `Sample` and `Group` header rows
(the MetaboAnalyst export), or a results workbook containing
`Index references` and `Sample_*_Compositions_AUCs` sheets. The workbook
importer matches samples by sample number and reports composition-level
AUCs. Absent workbook entries remain missing. CSV values, including
explicit zeros, are retained as exported.

## Usage

``` r
read_glycogenius(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to a CSV or XLSX export.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- glycan_type:

  Glycan type. One of "N", "O-GalNAc", "O-GlcNAc", "O-Man", "O-Fuc", or
  "O-Glc". Default is "N".

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

## Value

A
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html).
The source CSV group is included in `colData` as `glycogenius_group`.

## Details

Peak IDs and retention times are retained for peak-separated CSVs.
Slash-separated alternatives are kept as a single feature with a missing
composition. The original label is retained in `glycan`. `Am` and `E`
count toward NeuAc, `AmG` and `EG` toward NeuGc. Internal standards are
excluded.

## Examples

``` r
if (file.exists("glycan_abundance_table.csv")) {
  read_glycogenius("glycan_abundance_table.csv")
}
```
