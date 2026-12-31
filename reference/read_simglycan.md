# Read SimGlycan MS/MS glycan assignments

Each acquisition in `File Name@Scan No` is a sample. The binary assay
counts a candidate once per acquisition, even across repeated scans.
Distinct glycan IDs with the same composition remain separate.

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

  One or more local paths or HTTP(S) URLs. Supply either tab-delimited
  SimGlycan 4.5 reports (CSV, TSV or TXT) or SimGlycan 5.60 workbooks
  (XLS) in each call.

- sample_info:

  Local path or HTTP(S) URL of the sample information CSV, or a sample
  information data.frame/tibble.

- glycan_type:

  Glycan class. For 4.5, inferred as `"N"` or `"O-GalNAc"` from a single
  class of assignments. The XLS export omits the class and defaults to
  `"others"`. Supply a known class such as `"N"` if it applies to the
  entire experiment.

- sample_name_converter:

  A function to convert sample names from file paths. The function
  should take a character vector of old sample names and return new
  sample names. Note that sample names in `sample_info` should match the
  new names. If NULL, original names are kept.

- max_rank:

  For 4.5, include ranks up to this value, including ties. Defaults
  to 1. Omit this argument for unranked XLS reports.

## Value

A
[`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
with a binary assay, `glycan_id`, raw `composition` and parsed
`glycan_composition`. XLS reports supply the underivatized
`molecular_formula` and leave `glycan_sequence` missing. A terminal Asn,
Ser, Ser/Thr, Cer or PP-Dol attachment is recorded in `aglycone` and
excluded from the glycan counts. If a component cannot be represented,
the XLS detection and raw composition are retained with a warning and
the entire parsed composition is missing.

## Details

SimGlycan 4.5 reports include ranks and sequences. The unranked 5.60 XLS
export (as in
[PXD012459](https://www.ebi.ac.uk/pride/archive/projects/PXD012459)) has
one sheet with headers on the second row. All reported matches are
included. Scans marked as having no results add no detections.

## Examples

``` r
if (file.exists("GGpReport4.5.csv")) {
  read_simglycan("GGpReport4.5.csv")
}
if (file.exists("LCMglycan1A.xls")) {
  read_simglycan("LCMglycan1A.xls")
}
```
