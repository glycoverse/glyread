# Changelog

## glyread (development version)

- [`read_simglycan()`](https://glycoverse.github.io/glyread/dev/reference/read_simglycan.md)
  now imports unranked glycan detections from SimGlycan 5.60 XLS
  workbooks. (#51)
- New
  [`read_gpseeker()`](https://glycoverse.github.io/glyread/dev/reference/read_gpseeker.md)
  imports ranked N-glycopeptide candidates from GPSeeker text reports
  and preserves isomer assignments. (#45)
- New
  [`read_grable()`](https://glycoverse.github.io/glyread/dev/reference/read_grable.md)
  imports monoisotopic peak intensities from GRable selection workbooks
  and excludes ambiguous assignments. (#47)
- New
  [`read_lacytools()`](https://glycoverse.github.io/glyread/dev/reference/read_lacytools.md)
  reads charge-specific glycopeptide intensities and optional target
  mappings from LaCyTools summaries. (#49)
- New
  [`read_glycandia()`](https://glycoverse.github.io/glyread/dev/reference/read_glycandia.md)
  reads MS1 or MS2 heights from GlycanDIA Finder combined composition
  tables. (#38)
- New
  [`read_protein_prospector()`](https://glycoverse.github.io/glyread/dev/reference/read_protein_prospector.md)
  imports glycopeptide matches and precursor intensities from Protein
  Prospector reports. (#41)
- New
  [`read_gpquest()`](https://glycoverse.github.io/glyread/dev/reference/read_gpquest.md)
  imports GPQuest 2 N- or O-glycopeptide detections or summed TMT
  reporter intensities. (#43)
- New
  [`read_gprodia()`](https://glycoverse.github.io/glyread/dev/reference/read_gprodia.md)
  imports aligned GproDIA precursor intensities and glycoform
  assignments from TSV reports. (#37)
- New
  [`read_massytools()`](https://glycoverse.github.io/glyread/dev/reference/read_massytools.md)
  imports absolute glycan areas with or without background subtraction
  from MassyTools summaries. (#42)
- New
  [`read_multiglycan()`](https://glycoverse.github.io/glyread/dev/reference/read_multiglycan.md)
  imports LC peak areas or intensities from label-free MultiGlycan-ESI
  reports. (#50)
- New
  [`read_candy_crunch()`](https://glycoverse.github.io/glyread/dev/reference/read_candy_crunch.md)
  imports CandyCrunch single-run predictions and batch feature tables
  from CSV and XLSX files into a `GlycomicSE`. (#36)
- New
  [`read_simglycan()`](https://glycoverse.github.io/glyread/dev/reference/read_simglycan.md)
  imports ranked glycan detections from SimGlycan MS/MS reports. (#44)
- New
  [`read_metamorpheus()`](https://glycoverse.github.io/glyread/dev/reference/read_metamorpheus.md)
  imports N-glycopeptide and O-Pair identifications with site
  localization from MetaMorpheus PSM tables. (#39)
- New
  [`read_glyco_decipher_glypep_quant()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher_glypep_quant.md)
  and
  [`read_pglyco3_glypep_quant()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher_glypep_quant.md)
  import site-specific glycan and glycopeptide abundances from
  GlyPep-Quant CSV files. (#35)
- New
  [`read_glycogenius()`](https://glycoverse.github.io/glyread/dev/reference/read_glycogenius.md)
  imports peak or composition abundance CSVs and composition AUCs from
  GlycoGenius workbooks. (#40)
- New
  [`read_glyconote()`](https://glycoverse.github.io/glyread/dev/reference/read_glyconote.md)
  imports total MS/MS intensities from GlycoNote identification
  workbooks. (#46)
- New
  [`read_glycresoft()`](https://glycoverse.github.io/glyread/dev/reference/read_glycresoft.md)
  imports glycan chromatograms and N-glycopeptide signals from
  GlycReSoft CSV exports. (#48)
- [`read_glyco_decipher()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher.md)
  now keeps one row per reported feature in `site.csv`, so records with
  different modifications are kept intactly. (#34)
- [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md)
  now reads site-specific glycan abundances from `Quant.site.list`.
  (#33)
- [`read_byonic_byologic()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_byologic.md)
  and
  [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  now exclude identifications whose protein field contains `>Reverse`
  before calculating abundances. (#32)
- [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  now reads `Quant.site.list`, the recommended input for site-specific
  glycan abundances. `Quant.spectra.list` remains available for
  peptide-level analysis. (#31)
- [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  now matches glycans to peptide modifications by monoisotopic mass on
  any residue and retains unresolved assignments with a summary warning.
  (#30)
- [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  now calculates protein sites from the peptide start and the position
  of the modified residue within the peptide. (#30)
- `read_*()` now accepts HTTP(S) URLs for result files and sample
  information CSVs, including GitHub file links. (#24)

## glyread 0.12.5

### Minor improvements and bug fixes

- [`read_glyhunter()`](https://glycoverse.github.io/glyread/dev/reference/read_glyhunter.md)
  documentation uses LaTeX-compatible linkage labels so the PDF
  reference manual builds with pdflatex.

## glyread 0.12.4

### Minor improvements and bug fixes

- `glyread` requires glyexp 0.20.0 or later for the current experiment
  name and abundance-scale contracts.
- pGlyco composition parsing distinguishes `H` from `pH` and `aH`,
  preventing extra hexoses when modified residues appear first or
  without unmodified hexose. (#19)

## glyread 0.12.3

- Package checks now accept additional `glyexp` metadata fields,
  including `scale`, while retaining validation of reader metadata.
  (#23)
- [`read_pglyco3()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md),
  [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md),
  [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md),
  and
  [`read_glyco_decipher()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher.md)
  now retain pre-inference protein accessions in the `protein_group`
  column of `rowData`, combining candidates for aggregated glycopeptides
  without changing quantification.

## glyread 0.12.2

- [`read_pglyco3()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md)
  now parses `G` as NeuGc instead of HexA in glycan compositions.

## glyread 0.12.1

- The minimum `glyexp` version is now 0.16.0 for the Stage II container
  migration in glycoverse/glyexp#15. (#15)

## glyread 0.12.0

### Breaking changes

- All `read_*()` functions now return
  [`glyexp::GlycomicSE`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
  or
  [`glyexp::GlycoproteomicSE`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
  objects; code using legacy `glyexp::experiment()` fields must migrate
  to `SummarizedExperiment` assays, `rowData`, `colData`, and metadata.
  (#14)

## glyread 0.11.0

### New features

- [`read_byonic_byologic()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_byologic.md)
  and
  [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  now have a new logic to handle glycopeptides with multiple glycosites.
  A `multisite` parameter is added to control this. If
  `multisite = "expand"` (default), glycopeptides with multiple
  glycosites will be expanded into multiple rows, each with one
  glycosite. If `multisite = "drop"`, multisite glycopeptides will be
  dropped (#11).

### Minor improvements and bug fixes

- Fix the bug that
  [`read_byonic_byologic()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_byologic.md)
  and
  [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  could not handle glycopeptides with multiple glycosites correctly
  (#11).

## glyread 0.10.0

### New features

- Add a `preset` parameter to
  [`read_glyhunter()`](https://glycoverse.github.io/glyread/dev/reference/read_glyhunter.md).
  This adds the support for reading glycomics data with sialic acid
  linkage specific methylamidation used in the unpublished Nature
  Protocols paper by Fu et al. (2026) (#8).

### Minor improvements and bug fixes

- Fix the bug that the name converter was not used in
  [`read_glyhunter()`](https://glycoverse.github.io/glyread/dev/reference/read_glyhunter.md)
  (#9).

## glyread 0.9.2

## glyread 0.9.1

### Minor improvements and bug fixes

- Update dependency strategy.

## glyread 0.9.0

### New features

- Add
  [`read_glycan_finder()`](https://glycoverse.github.io/glyread/dev/reference/read_glycan_finder.md)
  to import glycoproteomics results from Peaks GlycanFinder (#6).

## glyread 0.8.4

### Minor improvements and bug fixes

- Variable IDs in all `read_xxx()` functions are now standardized using
  meaningful names (e.g., `P13674-N259-Hex(4)HexNAc(4)dHex(3)NeuAc(1)`)
  instead of generic IDs (e.g., `GP1`).
- [`read_pglyco3()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md)
  now correctly converts “J” to “N” in the peptide column for pGlyco3
  output.

## glyread 0.8.3

### Minor improvements

- `glycan_type` parameter now supports “O-GalNAc”, “O-GlcNAc”, “O-Man”,
  “O-Fuc”, and “O-Glc”. “O” is not a valid value anymore. This is to be
  in consistent with the update introduced in `glyexp` 0.10.2.

## glyread 0.8.2

### Minor improvements and fixes

- glyread now depends on the CRAN version of glyparse.

## glyread 0.8.1

### Minor improvements and fixes

- glyread now depends on the CRAN version of glyrepr.

## glyread 0.8.0

### New features

- [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)
  now has a 0/1 expression matrix, indicating whether each glycopeptide
  was identified in each sample.
- [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)
  now performs protein inference automatically to resolve protein
  ambiguity.

### Minor improvements and bug fixes

- Protein inference algorithm is optimized for performance.

## glyread 0.7.0

### Breaking changes

- [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)
  has been redesigned with a new API. It now returns an
  \[glyexp::experiment()\] object instead of a tibble, to be consistent
  with other `read_xxx()` functions. As StrucGP doesn’t support
  quantification, the expression matrix is filled with `NA` values.

## glyread 0.6.3

### Minor improvements and bug fixes

- Fix the bug in
  [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)
  that glycan compositions with “NeuGc” could not be parsed.
- Fix the bug in
  [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)
  that glycan structures with additional modifications
  (e.g. “+Ammonium(+17)”) could not be parsed.
- Fix the bug in
  [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)
  that sample information was not included in result tibble.

## glyread 0.6.2

### Minor improvements and bug fixes

- Fix bugs introduced by the breaking changes in `glyexp` 0.10.0.

## glyread 0.6.1

### Minor improvements and bug fixes

- Update dependencies to depend on release versions of glycoverse
  packages.

## glyread 0.6.0

### New features

- Add
  [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)
  to read results from StrucGP.
- Add
  [`read_glyco_decipher()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher.md)
  to read results from Glyco-Decipher.

### Minor improvements

- [`read_byonic_byologic()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_byologic.md)
  and
  [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  do not drop glycopeptides with uncertain sites anymore. Instead, they
  fill the “protein_site” column with `NA` for these glycopeptides.

## glyread 0.5.0

### Breaking changes

- Add a `parse_structure` parameter to
  [`read_pglyco3()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md)
  and
  [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md).
  If `FALSE` (default), glycan structure strings are not parsed, and
  “glycan_structure” column will not be in the variable information
  tibble. This improves performance when structure-based analysis is not
  needed, and avoids implicitly implying that the structures given by
  pGlyco3 is accurate. Well, they are not.

### Minor improvements and bug fixes

- [`read_pglyco3()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md)
  and
  [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md)
  now correctly parse “pH” and “aH” monosaccharides in glycan
  compositions and glycan structures.
- Messages about protein inference changes from “Performing protein
  inference” to “Finding leader proteins” to better illustrate what is
  actually happening. Relavent documentations are also updated.
- Add a “Varaible information” section to documentations of all
  functions. This includes the descriptions of columns in the variable
  information tibble.
- Fix a bug that Uniprot isomers (“O75882-2”) could not be parsed
  correctly.

## glyread 0.4.2

### Minor improvements

- Remove redundant emoji in the “Getting Started” vignette.

## glyread 0.4.1

### Minor improvements

- Add a “Getting Started” vignette.

## glyread 0.4.0

### Major changes

This is a big update! In addition to several new workflows supported, we
redesign the API to make `read_xxx()` functions behave more
consistently. Now the `read_xxx()` functions will try to return
experiments with similar variable information format. To ensure this,
some functions perform protein inference automatically to resolve
protein ambiguity, and some functions add a “gene” column by mapping
protein accessions to gene symbols. Besides, all `read_xxx()` functions
now aggregate quantification from PSM to the glycopeptide level.

Detailed list:

- Add
  [`read_pglyco3()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md)
  to read results from pGlyco3 (with built-in quantification).
- Add
  [`read_byonic_byologic()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_byologic.md)
  to read results from Byonic with Byologic quantification.
- All functions now automatically perform PSM aggregation to ensure
  glycopeptide-level quantification.
- Redesign
  [`read_msfragger()`](https://glycoverse.github.io/glyread/dev/reference/read_msfragger.md)
  to support multiple PSM files. No awkward manul post-processing is
  needed anymore.

### Minor improvements

- Remove `protein_inference_method` parameter from
  [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md).
  The function now performs the “parsimony” protein inference algorithm.
- Optimize the logic of protein inference. For ties, alphabetical order
  is used.

## glyread 0.3.2

### Minor improvements

- Use
  [`AnnotationDbi::mapIds()`](https://rdrr.io/pkg/AnnotationDbi/man/AnnotationDb-class.html)
  to convert protein IDs to gene symbols.
- Remove `clusterProfiler` from Suggests.

### Bug fixes

- Try to fix the R CMD check errors on Github Actions.

## glyread 0.3.1

### Minor improvements

- [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  now only perform gene symbol conversion if both `clusterProfiler` and
  the specified OrgDb package (e.g., `org.Hs.eg.db`) are installed. If
  not, the gene column is omitted and a message is shown. This improves
  robustness in minimal or CI environments.
- `clusterProfiler` and `org.Hs.eg.db` are now listed under Suggests,
  not Imports.

## glyread 0.3.0

### Major changes

- Add
  [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
  for reading results from Byonic identification and pGlycoQuant
  quantification.
- Add
  [`read_msfragger()`](https://glycoverse.github.io/glyread/dev/reference/read_msfragger.md)
  for reading results from MSFragger-Glyco.
- [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md)
  now performs protein inference automatically to resolve protein
  ambiguity. This means, the variable information tibble now contains
  “protein”, “gene”, and “protein_site” columns. The previous ambiguous
  “proteins”, “genes”, and “protein_sites” columns are removed.

## glyread 0.2.1

### Minor changes

- The “proteins” column of
  [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md)
  now contains protein uniprot accessions, e.g. “P08185”. When multiple
  proteins exist, separated with semicolon, e.g. “P08185;P04196”.
