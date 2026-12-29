# Read a MassyTools glycan area summary

Imports the absolute `Intensities (Area)` or
`Background Subtracted Intensities (Area)` section of a tab-separated
`*_summary.txt` report. Samples are spectra. Each analyte and charge
state remains a separate feature. Relative intensities and quality
metrics are excluded.

## Usage

``` r
read_massytools(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to the MassyTools TXT summary.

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
of absolute peak areas. The `background_subtracted` metadata field
identifies the section used.

## Details

The reader expects the MassyTools building blocks H (Hex), N (HexNAc), F
(Fuc), S (NeuAc), E (ethylated NeuAc), L (lactonized NeuAc) and M
(methylated NeuAc). It retains the analyte label and derivatization
counts in the row data and combines all forms of NeuAc for composition.
Negative background-corrected values are set to `NA` with a warning
because the abundance assay requires nonnegative values.

## Examples

``` r
if (file.exists("run_summary.txt")) {
  read_massytools("run_summary.txt")
}
```
