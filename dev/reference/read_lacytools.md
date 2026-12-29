# Read LaCyTools targeted glycopeptide summaries

Imports charge-specific `Absolute Intensity (Background Subtracted, z+)`
sections. Each analyte and charge state is a separate feature. Empty
cells and negative corrected intensities are missing, with a warning for
negative values. Relative intensities, noise and other quality sections
are excluded.

## Usage

``` r
read_lacytools(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  targets = NULL
)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to a LaCyTools TXT or TSV summary.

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

- targets:

  Optional data frame with a unique `target` column, a `protein`
  accession and a one-based `protein_site` for each peptide block.

## Value

A
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
with absolute intensities.

## Details

Analyte labels must contain a peptide block followed by the glycan, as
in `IgGI1H5N4F1S2`. The glycan begins with H and N and can include F
(Fuc) and S (NeuAc). The peptide block is retained in `target`. Without
a target map, `protein` contains the block label and `protein_site` is
missing. The reader does not infer accessions or sites from labels.

## Examples

``` r
if (file.exists("summary_lacytools.txt")) {
  read_lacytools("summary_lacytools.txt")
}
```
