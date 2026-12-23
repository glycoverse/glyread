# CandyCrunch 1.0.6 regression fixtures

These are unedited result tables from [CandyCrunch 1.0.6](https://pypi.org/project/candycrunch/1.0.6/)
with glycowork 1.12.3. Tests read the saved exports offline. The expected
values describe these files, without assuming that a future model will make
the same predictions.

## Experimental batches

The inputs come from [GlycoPOST GPST000169 in the upstream test data](https://github.com/BojarLab/CandyCrunch/tree/v1.0.6/tests/data/GPST000169).
Run the following in that directory with Bash to reproduce the two batches.
The filenames include a space in `Lysis treated`.

```bash
export LC_ALL=C
candycrunch_predict --spectra_filepath *OGlycan*.xlsx --glycan_class O \
  --intra_cat_thresh 1.0 --n_jobs 1 --output GPST000169_O.csv
candycrunch_predict --spectra_filepath *NGlycan*.xlsx --glycan_class N \
  --intra_cat_thresh 1.0 --n_jobs 1 --output GPST000169_N.xlsx
```

The O-glycan table covers four non-transfected runs (19 through 22).
The N-glycan table covers four standard transfection runs (10, 11, 12, 9
in filename order). Both include peaks without a predicted structure and
missing observations across runs.

## Porcine gastric mucin

The two `self_test_candycrunch` files are the CSV and Excel downloads from
**Try the example run** in the [browser app](https://bojarlab.github.io/CandyCrunch/).
Its [O-glycan example](https://github.com/BojarLab/CandyCrunch/blob/v1.0.6/packaging/self_test.mzML)
is an excerpt of GPST000029 (`CA_PGMLAD_OG_051017`).

For `collision.csv`, two copies of that same mzML file exercise the column
names produced when a run name begins with `evidence_`. They represent one
experiment duplicated for this test.

```bash
cp self_test.mzML evidence_ctrl.mzML
cp self_test.mzML 002.mzML
candycrunch_predict --spectra_filepath evidence_ctrl.mzML 002.mzML \
  --glycan_class O --intra_cat_thresh 1.0 --n_jobs 1 \
  --plot_glycans True --output collision.csv
```
