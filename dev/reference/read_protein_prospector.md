# Read Protein Prospector glycopeptide search results

Import a tab-delimited glycopeptide report with one selected match per
spectrum. Apply any desired score and false discovery rate filters
before export. Each `Fraction` is treated as a separate sample. The
assay sums reported precursor `Intensity` across spectra and charge
states with the same peptide, modifications, glycan and protein mapping.
These are scan-level intensities, not integrated chromatographic areas.

## Usage

``` r
read_protein_prospector(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to the tab-separated TXT or TSV file.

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
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
with summed precursor intensity.

## Details

A single glycan must be marked with `*` before the site separator in
`Mods`. Missing and ambiguous localizations retain the original
modification string with missing site coordinates. Shared peptides use
the first accession and its matching start, retaining all accessions and
starts in `protein_group` and `protein_starts`.

## Examples

``` r
if (file.exists("PP_newsearch_glyc201.txt")) {
  read_protein_prospector("PP_newsearch_glyc201.txt")
}
```
