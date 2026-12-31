# Read GlycoNote MS2 identification workbooks

Imports the `Library` sheet of one or more `*-Glyconote-Result-MS2.xlsx`
files. Each row contains the total MS/MS intensity of a glycan across
matched spectra. These totals are distinct from MS1 peak areas.
Retention-time bins in the same sheet are not independent samples.
Features are matched by composition, source description and glycan mass.
A missing library entry yields a missing assay value.

## Usage

``` r
read_glyconote(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
)
```

## Arguments

- fp:

  Character vector of local XLSX paths or HTTP(S) URLs, one per sample.
  Names, if supplied, identify the samples. Otherwise the file basename
  without the GlycoNote result suffix is used.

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
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
containing total MS/MS intensities.

## Examples

``` r
if (file.exists("sample-Glyconote-Result-MS2.xlsx")) {
  read_glyconote("sample-Glyconote-Result-MS2.xlsx")
}
```
