# Read GPSeeker N-glycopeptide search candidates

Import a tab-delimited GPSeeker spectrum match table. Use a forward
search report and apply any required FDR filtering before import. Known
reverse database markers (`_reverse_` and `_r_`) are rejected. The
reader cannot establish a false discovery rate from `TopN`.

## Usage

``` r
read_gpseeker(fp, sample_info = NULL, sample_name_converter = NULL, top_n = 1L)
```

## Arguments

- fp:

  Local path or HTTP(S) URL to a GPSeeker TXT or TSV file.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- sample_name_converter:

  Optional function applied to the file basenames in `Dataset`,
  including extensions.

- top_n:

  Largest `TopN` rank to keep. Defaults to 1, including ties.

## Value

A
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
of binary N-glycopeptide detections.

## Details

A one in the assay means the run contains at least one matching
candidate. Several linkage candidates can share a rank for the same
spectrum. Each distinct `g-Linkage.` string remains separate in
`glycan_linkage`, even when compositions agree. A match is not proof of
a unique structure. Peptide positions are calculated from `GlycoSite`
and `Start`.

## Examples

``` r
if (file.exists("TR1_LF.txt")) {
  read_gpseeker("TR1_LF.txt")
}
```
