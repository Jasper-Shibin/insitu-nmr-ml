# How the code works, in NMR terms

This guide assumes you know NMR well and have never written Python. It
follows one reaction series from the spectrometer to a conversion-vs-time
plot, then explains the parts that come later in the project.

## The big picture

```
Bruker folders ──> process each FID ──> integrate windows ──> conversion vs time ──> rate fit
 (io.py)           (processing.py)      (integration.py)      (timeseries.py)      (kinetics.py)

Later:  predicted shifts of candidates ──> fit candidate spectra to the crude spectrum
        (shift_prediction.py)              (mixture_fit.py)
```

Each box is one file in `src/insitu_nmr/`. A "module" in Python is just one
of these files; a "function" is a named recipe inside it, like a TopSpin AU
program: you give it inputs, it gives back outputs.

## 1. Settings file (`config/*.toml`)

Everything you would normally choose by hand lives in one text file per
reaction series: where the data are, LB, whether to trust TopSpin's own
processing, the reference peak, and the integration windows with their
proton counts. Open `config/imine_example.toml` in any text editor; every
line is commented. To analyse a new run you copy this file and edit it; you
do not touch the code.

Keeping settings in a file also means the same choices are used for every
spectrum and are written down, which is what a reviewer will ask for.

## 2. Reading data (`io.py`)

`find_experiments` looks inside the run folder for numbered EXPNO folders
that contain a `fid`, and sorts them 1, 2, 3 ... 10 (not 1, 10, 2).

`read_fid` reads the raw FID and the `acqus` parameters using **nmrglue**,
an open-source library that understands Bruker's file format. The FID comes
back as a list of complex numbers, one per acquired point.

`read_processed` instead reads `pdata/1/1r`, the spectrum you already
phased and baseline-corrected in TopSpin. Switch to it with
`use_topspin_processing = true` if you prefer your own processing.

`acquisition_time` reads `DATE` from `acqus`, the time stamp TopSpin writes
when an experiment finishes. That is how the time axis is built, so you do
not need to type in times.

## 3. Processing (`processing.py`)

The same steps you do in TopSpin, written out so every spectrum in the
series gets identical treatment:

| Step | TopSpin equivalent | What the code does |
|---|---|---|
| Digital filter | (automatic) | removes the group-delay points at the start of a Bruker FID |
| Line broadening | `em`, LB | multiplies the FID by a decaying exponential |
| Zero filling | SI | pads the FID with zeros for a smoother spectrum |
| Fourier transform | `ft` | time domain to frequency domain |
| Phase | `apk` or manual PHC0/PHC1 | see below |
| Baseline | `abs` | fits and subtracts a smooth polynomial |
| Reference | `sref` / calibrate | shifts the ppm axis so TMS (or solvent) is exactly where it should be |

**Automatic phasing.** A correctly phased 1H spectrum has almost no
negative intensity. The code tries zero-order phases from -180 to +180
degrees, keeps the one with the least negative area, then fine-tunes the
zero- and first-order phase together. If you would rather set the phases
yourself, put `p0` and `p1` in the settings file. (nmrglue's sign
convention can differ from TopSpin's, so check with a plot the first time.)

**Baseline.** A cubic polynomial is fitted to the spectrum, points sitting
clearly above it (peaks) are thrown out, and the fit is repeated until only
signal-free regions decide the baseline.

**Referencing.** The tallest point within ±0.2 ppm of the expected
reference (TMS 0.00 by default) is moved to exactly that value.

## 4. Integration (`integration.py`)

`integrate` measures the area between two ppm values, like dragging an
integral region in TopSpin. `integrate_regions` does this for every region
in the settings file and divides each by its number of protons, so a 1H
signal and a 2H signal can be compared directly.

`conversion` = product / (product + starting material), using those
per-proton integrals. Because both signals come from the same spectrum,
this ratio does not change with receiver gain, number of scans or slow
shimming drift. For imine formation: aldehyde CHO (about 10.0 ppm, 1H)
against imine CH=N (about 8.45 ppm, 1H).

## 5. The whole series (`timeseries.py`)

`analyse_series` loops over every EXPNO: read, process, integrate, record
the time. The result is a table with one row per spectrum:

| expno | time_min | aldehyde | imine | conversion |
|---|---|---|---|---|

saved as `results/.../conversion_vs_time.csv`, which opens in Excel or
Origin. In code this table is called a *DataFrame* (from the pandas
library); think of it as a spreadsheet held in memory.

## 6. Rate fit (`kinetics.py`)

Fits conversion(t) = x_max · (1 − e^(−k·t)) by least squares, the same
thing Origin's curve fitting does. You get k (per minute), its standard
error, the final conversion x_max (below 1 if the reaction stops at an
equilibrium, as imine formation can when water stays in the tube) and the
half-life ln2 / k.

## 7. Running it (`scripts/analyse_series.py`)

`python scripts/analyse_series.py config/imine_example.toml` does steps 2-6
and writes three files:

- `conversion_vs_time.csv`, the table
- `conversion_vs_time.png`, points plus the fitted curve
- `regions_stack.png`, every spectrum around each integration window,
  coloured from early (purple) to late (yellow). **Look at this first** on
  real data: it shows at a glance whether the windows catch the whole peak,
  whether a neighbouring peak creeps in, and whether peaks drift.

## 8. Fake data (`synthetic.py`) and tests (`tests/`)

Until your spectra are connected, `synthetic.py` writes folders that look
exactly like a TopSpin series: benzaldehyde + aniline → imine + water in
CDCl3 with TMS, 20 spectra 5 minutes apart, true k = 0.02 per minute. It
builds each FID as a sum of decaying oscillations at the right frequencies
(one per proton environment; multiplets are simplified to single lines),
adds noise, a deliberate 15° phase error and a 0.01 ppm referencing error,
then saves it in Bruker's binary format.

Because the true answer is known, the **tests** check that the code gets it
back: peaks at the right ppm, the phase error undone, conversion within
0.01 of the truth at every time point, k recovered within 5 %. Running
`pytest` runs them all in about 10 seconds. GitHub also runs them
automatically on every change, so a change that breaks something is caught
immediately. On fake data today the code recovers k = 0.0200 /min (true
0.02).

## 9. Later steps (placeholders, already working on fake data)

### Predicted shifts (`shift_prediction.py`)

The long-term plan is to ask "which molecules could be in the tube, and
where should their peaks be?" A shift predictor takes a structure (written
as a SMILES string, a one-line text code for a molecule, e.g. `O=Cc1ccccc1`
for benzaldehyde) and returns predicted 1H shifts. For now this file uses a
small hand-entered table; a real predictor (e.g. NMRNet++, CSP5, or
MestReNova predictions exported to a file) can be plugged in later without
changing anything else. `compare_predictions` pairs predicted with observed
peaks and reports the error, which is the basis of a predictor benchmark.

### Candidate-spectrum fit (`mixture_fit.py`)

For each candidate (starting materials, product, possible by-products) we
draw its expected spectrum from the predicted shifts. Then we find the
amounts of each candidate that, added together, best reproduce the measured
spectrum, with amounts not allowed to go negative (the method is called
*non-negative least squares*, the same idea as a deconvolution). Each
candidate may slide by up to 0.05 ppm, because predictions are never exact.

The output is a mole fraction per candidate plus the share of signal left
unexplained. Lots of product and little unexplained signal means the
reaction did what we expected; a large unexplained share means something
in the tube is missing from the candidate list.

`python scripts/example_mixture_fit.py` runs this on the last fake spectrum
and finds 13 % benzaldehyde, 13 % aniline, 74 % imine, which is the true
composition. This is a simplified version of the approach in Venetos,
Hartwig & Persson (*J. Chem. Inf. Model.* 2024); their full version is
Bayesian, meaning it also reports how certain each amount is. That is a
later upgrade.

## Words you will meet

- **Python package**: a folder of code files (here `src/insitu_nmr/`).
- **Library**: someone else's package we use: *numpy* (arrays of numbers),
  *scipy* (fitting), *pandas* (tables), *matplotlib* (plots), *nmrglue*
  (NMR files and processing).
- **Environment**: the set of Python plus libraries the code needs.
  `environment.yml` lists them; `conda env create -f environment.yml`
  installs them.
- **Test**: a small program that checks a function gives a known answer.
- **Git / commit / pull request**: git keeps every version of the code. A
  commit is one saved change; a pull request is a proposed set of changes
  you review before they become the main version.
- **Machine learning**: so far the project uses none in the strict sense.
  The fits are classical least squares. ML enters through the shift
  predictors (models trained on large databases of assigned spectra).
