# Read SimGlycan ranked MS/MS glycan assignments

Read tab-separated SimGlycan 4.5 reports with a grouped header and
`File Name@Scan No` column. Each source file is a sample. The assay
records detection once per glycan ID, composition and sequence in a run.
Tied candidates remain separate. A precursor's intensity may be shared
across candidates or absent, so this reader uses binary detections.

## Usage

``` r
read_simglycan(
  fp,
  sample_info = NULL,
  glycan_type = NULL,
  sample_name_converter = NULL,
  max_rank = 1L
)
```

## Arguments

- fp:

  One or more local paths or HTTP(S) URLs to the tab-delimited CSV, TSV
  or TXT reports.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- glycan_type:

  Glycan class. Inferred as `"N"` for N-glycan reports or `"O-GalNAc"`
  for O-glycan reports by default. Supply a single class of glycans per
  import.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

- max_rank:

  Include matches with a glycan rank at or below this value, including
  ties. Defaults to 1.

## Value

A
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
with a binary assay, the original `glycan_id` and `glycan_sequence` and
a parsed `glycan_composition`.

## Examples

``` r
if (file.exists("GGpReport4.5.csv")) {
  read_simglycan("GGpReport4.5.csv")
}
```
