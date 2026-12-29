# Read an aligned GproDIA report

Imports the tab-separated `*_aligned.tsv` output of GproDIA after
multi-run alignment, with or without glycoform inference. Uses MS2
`Intensity` and the reported `filename` (including its extension).
Peptide and glycan decoys are excluded. No additional score cutoff is
imposed. Missing measurements remain missing.

## Usage

``` r
read_gprodia(
  fp,
  sample_info = NULL,
  sample_name_converter = NULL,
  parse_structure = TRUE
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to an aligned GproDIA TSV file.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

- parse_structure:

  Also parse the reported topology into a `glycan_structure` column
  using
  [`glyparse::parse_pglyco_struc()`](https://glycoverse.github.io/glyparse/reference/parse_pglyco_struc.html).

## Value

A
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
of label-free N-glycopeptide intensities.

## Details

Each row represents an aligned precursor and its reported glycan.
Different charge states, modified sequences, alignment clusters and
inferred glycan structures remain separate. `glycan_topology` preserves
the original string even when parsing is disabled. In the N-glycopeptide
library, J represents N. The first listed protein and its corresponding
site are used for the standard fields. All candidate accessions and
sites are retained in `protein_group` and `protein_sites` in source
order.

## Examples

``` r
if (file.exists("serum_uis_aligned.tsv")) {
  read_gprodia("serum_uis_aligned.tsv")
}
```
