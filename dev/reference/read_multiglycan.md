# Read MultiGlycan-ESI merged LC peaks

Import the main CSV from a label-free MultiGlycan-ESI search, one file
per sample. The file starts with the search parameters followed by the
merged LC peak table. The scan-level `_FullList.csv` and labeled
quantification tables have different units and are not accepted.

## Usage

``` r
read_multiglycan(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  measure = c("area", "intensity")
)
```

## Arguments

- fp:

  Paths or HTTP(S) URLs to MultiGlycan CSV files. Names identify
  samples. By default the sample is the basename from the `Raw Files`
  parameter without the `.raw` extension.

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

- measure:

  Sum `LC Peak Area` (the default) or `Peak Intensity`. Use the same
  measure and derivatization settings for all samples.

## Value

A
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
with one row per glycan composition.

## Details

The five counts are HexNAc, Hex, dHex, NeuAc and NeuGc. Peak values are
summed by composition within each run, including separated isomers. An
unobserved composition is missing. Explicit zeros are preserved.

## Examples

``` r
if (file.exists("run.csv")) {
  read_multiglycan("run.csv", measure = "area")
}
```
