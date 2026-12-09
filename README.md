# insitu-nmr-ml

Checking whether a reaction run inside an NMR tube worked, from the 1H
spectra recorded while it runs.

You put the reaction in the tube, record a 1H spectrum every few minutes,
and this code reads the Bruker data, processes every spectrum the same
way, integrates the starting-material and product signals, and gives you
**conversion vs time**, a rate constant and a half-life. The first test
case is imine formation (aldehyde CHO at about 10.0 ppm disappearing, imine
CH=N at about 8.45 ppm appearing).

**New to the code? Read [docs/WALKTHROUGH.md](docs/WALKTHROUGH.md).** It
explains every part in NMR terms and assumes no programming background.

## What it does

| Step | What happens | File |
|---|---|---|
| Read | Finds the numbered EXPNO folders of a run and reads each `fid` and `acqus` (or your TopSpin-processed `1r`) | `io.py` |
| Process | Digital filter, LB, zero filling, FT, automatic phasing, baseline, referencing to TMS or solvent | `processing.py` |
| Integrate | Areas over your ppm windows, divided by proton count; conversion = product / (product + starting material) | `integration.py` |
| Series | Repeats the above for every spectrum and saves a table | `timeseries.py` |
| Rate fit | First-order fit: k, final conversion, half-life | `kinetics.py` |
| Later | Predicted shifts of candidate molecules, and fitting candidate spectra to a crude spectrum (after Venetos, Hartwig & Persson, *J. Chem. Inf. Model.* 2024). Early versions that work on fake data | `shift_prediction.py`, `mixture_fit.py` |

## Install (once)

1. Install [Miniconda](https://docs.conda.io/en/latest/miniconda.html),
   a free Python installer for Windows, macOS and Linux.
2. Download this repository: the green **Code** button on GitHub, then
   **Download ZIP** (and unzip it), or `git clone` it if you use git.
3. Open **Anaconda Prompt** (Windows) or a terminal (macOS/Linux), go into
   the folder, and create the environment:

   ```bash
   cd path/to/insitu-nmr-ml
   conda env create -f environment.yml
   ```

4. Every time you open a new prompt to use the code, first run:

   ```bash
   conda activate insitu-nmr
   ```

## Try it on fake data

```bash
python scripts/make_synthetic_data.py                      # writes a fake Bruker series
python scripts/analyse_series.py config/imine_example.toml # analyses it
python scripts/example_mixture_fit.py                      # candidate-spectrum fit
pytest                                                     # runs the automatic checks
```

The fake series is benzaldehyde + aniline giving the imine in CDCl3, 20
spectra 5 minutes apart, with a true rate constant of 0.02 per minute. The
analysis should report k close to 0.0200 /min.

## Run it on your own data

1. **Copy the settings file.** Copy `config/imine_example.toml` to a new
   name for your run, e.g. `config/imine_run1.toml`.
2. **Edit it in any text editor** (Notepad is fine). Every line is
   commented. The ones to check:
   - `series_folder`: the TopSpin data folder of the run, the one that
     contains the numbered experiment folders 1, 2, 3 ... Use forward
     slashes on Windows, e.g.
     `"C:/Bruker/TopSpin4.4/data/shibin/nmr/imine_run1"`.
   - `ref_ppm`: your reference peak (TMS 0.00, CHCl3 7.26, DMSO 2.50 ...).
   - the `[regions...]` blocks: integration windows in ppm and how many
     protons each signal represents.
   - `use_topspin_processing = true` if you would rather use the spectra
     you already phased and baseline-corrected in TopSpin.
3. **Run it:**

   ```bash
   python scripts/analyse_series.py config/imine_run1.toml
   ```

4. **Check the results** in the `output_folder` named in your settings
   file:
   - `regions_stack.png`: every spectrum around each integration window,
     early in purple to late in yellow. **Look at this first** to confirm
     the windows catch the whole peak and nothing else.
   - `conversion_vs_time.csv`: one row per spectrum, opens in Excel or
     Origin.
   - `conversion_vs_time.png`: conversion with the fitted curve.

Your spectra never go to GitHub: the `data/` and `results/` folders are
excluded, and your Bruker data can stay wherever TopSpin keeps them.

Currently supported: a series stored as separate numbered 1D experiments.
A single pseudo-2D experiment (`ser` file) is not supported yet.

## Repository layout

```
src/insitu_nmr/       the code, one file per step (table above)
scripts/              the programs you run
config/               settings files, one per reaction series
tests/                automatic checks against fake data with known answers
docs/WALKTHROUGH.md   plain-language guide to the code
environment.yml       list of software the code needs
data/  results/       on your computer only, never uploaded
```

## Status

Tested on fake data only (12 automatic checks, run on GitHub at every
change). Next: run on real imine-formation series.
