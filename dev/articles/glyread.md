# Get Started with glyread

Glycomics and glycoproteomics data find their home in `GlycomicSE` and
`GlycoproteomicSE` objects from
[glyexp](https://github.com/glycoverse/glyexp)—a tidy, structured format
designed specifically for glycobiology workflows. Working with
glycopeptide identification tools like `pGlyco3` or `MSFragger-Glyco`?
You can seamlessly import your results into `GlycomicSE` and
`GlycoproteomicSE` objects with just a few lines of code using
`glyread`.

## One function, two files — that’s it

Getting started is straightforward. First, pick the function that
matches your identification software. `glyread` currently plays nicely
with these popular tools:

- Byonic (quantification with Byologic):
  [`read_byonic_byologic()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_byologic.md)
- Byonic (quantification with pGlycoQuant):
  [`read_byonic_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_byonic_pglycoquant.md)
- CandyCrunch (single-run or batch glycomics results):
  [`read_candy_crunch()`](https://glycoverse.github.io/glyread/dev/reference/read_candy_crunch.md)
- GlycoGenius (abundance CSV or composition workbook):
  [`read_glycogenius()`](https://glycoverse.github.io/glyread/dev/reference/read_glycogenius.md)
- GlycoNote (MS2 Library sheet):
  [`read_glyconote()`](https://glycoverse.github.io/glyread/dev/reference/read_glyconote.md)
- GlycReSoft (glycan and N-glycopeptide chromatograms):
  [`read_glycresoft()`](https://glycoverse.github.io/glyread/dev/reference/read_glycresoft.md)
- Peaks GlycanFinder:
  [`read_glycan_finder()`](https://glycoverse.github.io/glyread/dev/reference/read_glycan_finder.md)
- Glyco-Decipher:
  [`read_glyco_decipher()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher.md)
- Glyco-Decipher (quantification with GlyPep-Quant):
  [`read_glyco_decipher_glypep_quant()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher_glypep_quant.md)
- GproDIA (aligned DIA reports):
  [`read_gprodia()`](https://glycoverse.github.io/glyread/dev/reference/read_gprodia.md)
- GPQuest 2 (identifications or TMT reporters):
  [`read_gpquest()`](https://glycoverse.github.io/glyread/dev/reference/read_gpquest.md)
- GlycanDIA Finder (combined composition table):
  [`read_glycandia()`](https://glycoverse.github.io/glyread/dev/reference/read_glycandia.md)
- MassyTools (targeted glycan areas):
  [`read_massytools()`](https://glycoverse.github.io/glyread/dev/reference/read_massytools.md)
- GPSeeker (N-glycopeptide candidates):
  [`read_gpseeker()`](https://glycoverse.github.io/glyread/dev/reference/read_gpseeker.md)
- GRable (selection workbooks):
  [`read_grable()`](https://glycoverse.github.io/glyread/dev/reference/read_grable.md)
- LaCyTools (targeted glycopeptide intensities):
  [`read_lacytools()`](https://glycoverse.github.io/glyread/dev/reference/read_lacytools.md)
- MSFragger-Glyco:
  [`read_msfragger()`](https://glycoverse.github.io/glyread/dev/reference/read_msfragger.md)
- MultiGlycan-ESI (merged LC peaks):
  [`read_multiglycan()`](https://glycoverse.github.io/glyread/dev/reference/read_multiglycan.md)
- MetaMorpheus (O-Pair or N-glycopeptide search):
  [`read_metamorpheus()`](https://glycoverse.github.io/glyread/dev/reference/read_metamorpheus.md)
- pGlyco3 (built-in quantification):
  [`read_pglyco3()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md)
- pGlyco3 (quantification with GlyPep-Quant):
  [`read_pglyco3_glypep_quant()`](https://glycoverse.github.io/glyread/dev/reference/read_glyco_decipher_glypep_quant.md)
- pGlyco3 (quantification with pGlycoQuant):
  [`read_pglyco3_pglycoquant()`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3_pglycoquant.md)
- Protein Prospector (glycopeptide report):
  [`read_protein_prospector()`](https://glycoverse.github.io/glyread/dev/reference/read_protein_prospector.md)
- SimGlycan (4.5 ranked MS/MS reports or 5.60 unranked XLS workbooks):
  [`read_simglycan()`](https://glycoverse.github.io/glyread/dev/reference/read_simglycan.md)
- StrucGP (no quantification):
  [`read_strucgp()`](https://glycoverse.github.io/glyread/dev/reference/read_strucgp.md)

Next, gather your two input files.

**File 1: Results file** This is the output from your identification
software. Each `read_*()` function expects a specific file format, so
check the function documentation to ensure you’re selecting the right
one.

**File 2: Sample information (CSV)** A simple two-column table that
tells `glyread` about your experimental design:

- `sample`: Sample names as they appear in your results file (order is
  flexible)
- `group`: Experimental conditions, treatments, or groupings (this is
  the recommended column name, but you have some flexibility here)

Pro tip: Quality control samples should be labeled “QC” in the `group`
column — this helps downstream analysis recognize them appropriately.

## Load your data

With your files ready, importing data is a one-liner. Here’s a practical
example: suppose you used pGlyco3 for identification and pGlycoQuant for
quantification, with results in `pglyco3_result.csv` and sample details
in `samples.csv`:

``` r

se <- read_pglyco3_pglycoquant("pglyco3_result.csv", sample_info = "samples.csv")
```

That’s it — your data is now ready for analysis in a `GlycoproteomicSE`
object.

## What’s next?

Each `read_*()` function has its own quirks and options — file format
variations, optional parameters, and output customizations. Check the
function-specific documentation with
[`?read_pglyco3`](https://glycoverse.github.io/glyread/dev/reference/read_pglyco3.md)
(or whichever function matches your workflow) to fine-tune your data
import.

Happy glyco-analyzing! 🍬
