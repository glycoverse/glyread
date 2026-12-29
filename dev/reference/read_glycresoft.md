# Read GlycReSoft glycan or N-glycopeptide LC-MS results

Import one GlycReSoft chromatogram CSV per sample. Supply either glycan
LC-MS results or N-glycopeptide LC-MS/MS results, not the separate
spectrum match exports. The assay sums `total_signal` for each
composition or modified glycopeptide and protein mapping.

## Usage

``` r
read_glycresoft(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  q_value = 0.01
)
```

## Arguments

- fp:

  Character vector of paths or HTTP(S) URLs to CSV reports. Names
  identify samples. Otherwise, sample names come from the analysis
  before `@` for peptides, or file basenames without `.csv` for glycans.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- glycan_type:

  Glycan class. Glycopeptide imports require `"N"`.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

- q_value:

  Maximum inclusive `q_value` for glycopeptide results only.

## Value

A
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
for glycan data or a
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
for N-glycopeptides.

## Details

For glycan runs, unidentified chromatograms, ambiguous assignments and
chromatograms used as mass shifts of other peaks are excluded. For
glycopeptide runs, each `group_id` contributes at most once. Shared
protein mappings across samples and peaks are combined in
`protein_group` and `protein_sites`. Peaks for the same modified
glycopeptide are linked when they share a protein and site, including
through a peak with multiple mappings. Disjoint mappings stay separate.
The first accession and its site are used for `protein` and
`protein_site`. Groups with conflicting passing glycopeptide assignments
are omitted. A zero without a chromatographic start time denotes an
identification without a measured signal and is imported as missing.

Protein positions use the zero-based `peptide_start` and the
`N-Glycosylation` marker. The `n_glycosylation_sites` column can include
other potential sites and is not used for localization.

## Examples

``` r
if (file.exists("sample.glycopeptides.csv")) {
  read_glycresoft("sample.glycopeptides.csv")
}
```
