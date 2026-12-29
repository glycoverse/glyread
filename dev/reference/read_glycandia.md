# Read a GlycanDIA Finder combined composition table

Imports `Glycan_composition_combined.csv` from the root of the GlycanDIA
Finder output directory. Each row is a compound and add-on mass pair.
Counts in the compound identifier refer to Hex, HexNAc, dHex, NeuAc and
optionally NeuGc, in that order. The library note and mass offset are
retained separately in the row metadata.

## Usage

``` r
read_glycandia(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  ms_level = c("MS2", "MS1")
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to the combined composition CSV.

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

- ms_level:

  Use the absolute summed heights of MS2 fragments (default) or MS1
  precursors. Reported zeros are preserved.

## Value

A
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
with one column per data file.

## Examples

``` r
if (file.exists("Glycan_composition_combined.csv")) {
  read_glycandia("Glycan_composition_combined.csv", ms_level = "MS1")
}
```
