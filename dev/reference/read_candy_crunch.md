# Read CandyCrunch glycomics results

Import a single-run prediction table or a batch feature table from
[CandyCrunch](https://github.com/BojarLab/CandyCrunch). Each reported
peak or isomer group keeps its own row, even when predictions are
identical.

## Usage

``` r
read_candy_crunch(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  parse_structure = TRUE
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL of a CandyCrunch CSV or XLSX result table.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- glycan_type:

  Glycan type. Use `"N"` (default), `"O"`, `"O-GalNAc"`, `"O-GlcNAc"`,
  `"O-Man"`, `"O-Fuc"`, `"O-Glc"`, `"HMO"` or `"GSL"`.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

- parse_structure:

  Include `top1_pred` as a parsed `glycan_structure` column (default
  `TRUE`). When `FALSE`, predictions are parsed only where needed to
  obtain missing compositions.

## Value

A
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
with the reported abundances, including zeros and missing values.
`rowData` includes `glycan_composition`, optionally `glycan_structure`,
and the reported annotations, including `mz`, `rt`, `charge` and
`glytoucan_id` when available. A missing or unparseable prediction gives
an `NA` structure.

## Details

For several runs, use the combined output of `wrap_inference_batch`.
Sample columns are paired with `evidence_<sample>` columns. Older tables
containing only `top1_pred` and sample columns are also supported.

For a single run, the reader uses `rel_abundance`, falling back to
`abundance` or, with a warning, `num_spectra` when intensities are
absent. The sample name comes from `condition_label` if present,
otherwise from the result file name without its extension. Sample
identifiers in `sample_info` must match the names after any conversion.

The reader accepts dictionary, residue-name and letter forms of
`composition`. In CandyCrunch shorthand, `A` denotes Neu5Ac and `S`
denotes sulfate. Missing compositions are derived from the top
prediction when possible. The original labels retain linkage-specific
information.

## Examples

``` r
fp <- tempfile(fileext = ".csv")
writeLines(c(
  "top1_pred,composition,run1,run2,evidence_run1,evidence_run2",
  "Gal(b1-3)GalNAc,H1N1,15.2,21.3,ms2,ms2",
  "Neu5Ac(a2-3)Gal(b1-3)GalNAc,H1N1A1,84.8,78.7,ms2,ms1_only"
), fp)
se <- read_candy_crunch(fp, glycan_type = "O-GalNAc")
#> ℹ No sample information file passed in. An empty tibble will be used.
unlink(fp)
```
