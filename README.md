# insitu-nmr-ml

Checking whether a reaction run inside an NMR tube worked, from a series of
1H spectra recorded while it runs.

**New here? Read [docs/WALKTHROUGH.md](docs/WALKTHROUGH.md)**: it explains
every part in NMR terms, with no programming background assumed.

## What it does today

1. Reads a Bruker time series (numbered EXPNO folders) straight from disk.
2. Processes each FID the same way: line broadening, zero filling, Fourier
   transform, automatic phasing, baseline correction, referencing to TMS or
   solvent. Or uses the spectra you already processed in TopSpin.
3. Integrates the ppm windows you choose (e.g. aldehyde CHO at 10.0 ppm,
   imine CH=N at 8.45 ppm) and turns them into conversion vs time.
4. Fits a first-order rate law to get k and the half-life.
5. Early versions of the next steps: comparing predicted shifts with
   observed peaks, and fitting predicted spectra of candidate molecules to a
   crude spectrum (after Venetos, Hartwig & Persson, *J. Chem. Inf. Model.*
   2024).

All of this is tested on fake Bruker data with a known answer, because the
real data are not connected yet.

## Quick start

```bash
conda env create -f environment.yml     # once
conda activate insitu-nmr

python scripts/make_synthetic_data.py                     # fake test series
python scripts/analyse_series.py config/imine_example.toml
python scripts/example_mixture_fit.py
pytest                                                    # run the checks
```

Results (CSV table and plots) go to `results/`.

## Using your own data

Copy `config/imine_example.toml` to e.g. `config/imine_run1.toml`, set
`series_folder` to the TopSpin data folder of the run, check the
integration windows and reference peak, and run
`python scripts/analyse_series.py config/imine_run1.toml`. Your spectra are
never uploaded: `data/` and `results/` are excluded from git.

## Layout

```
src/insitu_nmr/      the code, one file per step (see WALKTHROUGH)
scripts/             programs you run
config/              settings files, one per reaction series
tests/               automatic checks against fake data with known answers
docs/WALKTHROUGH.md  plain-language guide
data/  results/      local only, not uploaded
```
