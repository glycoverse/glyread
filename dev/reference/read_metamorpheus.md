# Read MetaMorpheus glycopeptide identifications

Reads `oglyco.psmtsv` (O-Pair) or `nglyco.psmtsv` from a single search.
Only target glycopeptide matches meeting the PSM q-value cutoff are
included. Samples are the source file basenames, including extensions.
Each feature is identified by the modified peptide, protein mapping,
composition and localization. Repeated identifications count once per
run.

## Usage

``` r
read_metamorpheus(
  fp,
  sample_info = NULL,
  glycan_type = NULL,
  sample_name_converter = NULL,
  q_value = 0.01
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to the glyco PSM TSV.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- glycan_type:

  Glycan class for this search. Defaults to `"O-GalNAc"` for O-Pair and
  `"N"` for N-glycopeptides.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

- q_value:

  Maximum inclusive PSM QValue, between 0 and 1.

## Value

A
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
with a binary identification assay. A zero means no passing
identification in that sample.

## Details

O-Pair Level1 and Level1b matches use the reported localized glycans,
with one row per localized site. Less certain matches retain the total
composition with missing sites. For N searches the site comes from the
N-glycosylation marker in the full sequence if unique. Ambiguous protein
mappings retain the first accession and all candidates in
`protein_group`. The protein position is missing if the start position
is ambiguous.

## Examples

``` r
if (file.exists("oglyco.psmtsv")) {
  read_metamorpheus("oglyco.psmtsv")
}
```
