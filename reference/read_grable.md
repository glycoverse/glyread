# Read GRable site-specific N-glycopeptide results

Imports the `Selection Results` sheet of GRable 1.0 workbooks, one per
sample. Uses the first `intensity` column (monoisotopic peak) and the
full glycan counts before `Hex[-core]`. A missing NeuAc column in a
three-residue search implies a count of zero.

## Usage

``` r
read_grable(fp, sample_info = NULL, sample_name_converter = NULL)
```

## Arguments

- fp:

  One or more paths or HTTP(S) URLs to GRable XLSX workbooks. Names
  identify samples. By default, use file basenames without
  `_Output-file_GRable.xlsx` or `.xlsx`.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

## Value

A
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
of N-glycopeptide peak intensities.

## Details

Unmatched rows are skipped. A peak assigned to different peptides,
modifications, peptide sites or compositions is excluded with a message.
Shared protein assignments for the same modified peptide and glycan are
counted once. For each feature, accessions and site annotations across
peaks and samples are retained in `protein_group` and
`site_annotations`. Peaks are aligned through shared accession and site
annotations, including through a peak with multiple mappings. Disjoint
mappings stay separate. The first accession in sorted order is used for
`protein`. A multi-site match retains its combined composition, with
site coordinates set to `NA`. Intensities are summed across distinct
peaks of the same feature.

## Examples

``` r
if (file.exists("hAGP_Output-file_GRable.xlsx")) {
  read_grable("hAGP_Output-file_GRable.xlsx")
}
```
