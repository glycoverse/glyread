# Read GPQuest 2 glycopeptide results

Imports CSV search results, excluding decoys, non-normal matches, and
records without the requested glycan assignment. Uses the selected
`NGLYCAN` or `OGLYCAN` composition before the adduct suffix. The plural
columns list alternatives and are not counted as extra identifications.
A spectrum may have candidates in both searches. Select one class per
import. GPQuest does not report site coordinates here, so they are
recorded as missing.

## Usage

``` r
read_gpquest(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  quant_method = c("identification", "TMT"),
  fdr = 0.01
)
```

## Arguments

- fp:

  Character vector of paths or HTTP(S) URLs to GPQuest CSV files. For
  identification, each file is a sample named from the vector names or
  file basenames without the extension. For TMT supply a single file.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- glycan_type:

  Use `"N"` for NGLYCAN and an O-glycan class such as `"O-GalNAc"` for
  OGLYCAN.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

- quant_method:

  Use `"identification"` for binary detections per run or `"TMT"` for
  summed channel intensities from the `Reporters` field.

- fdr:

  Maximum inclusive reported FDR as a fraction.

## Value

A
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
with one row per modified peptide, protein group and glycan composition.

## Examples

``` r
if (file.exists("run1.csv")) {
  read_gpquest("run1.csv")
}
```
