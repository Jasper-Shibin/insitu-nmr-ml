"""Fake Bruker data for testing.

Until the real imine-formation data are connected, this module writes
folders that look exactly like a TopSpin time series (numbered EXPNO
folders, each with ``fid`` and ``acqus``), so every other part of the code
can be run and checked against a known answer.

The fake reaction is benzaldehyde + aniline -> N-benzylideneaniline + water
in CDCl3 with TMS, following first-order kinetics. Signals are drawn as
simple Lorentzian lines (multiplets are lumped into one line per proton
environment) at typical literature shifts.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

# (ppm, number of protons) for each species. Approximate CDCl3 shifts.
SPECIES = {
    "benzaldehyde": [(10.00, 1), (7.88, 2), (7.63, 1), (7.53, 2)],
    "aniline": [(7.18, 2), (6.78, 1), (6.70, 2), (3.60, 2)],
    "imine": [(8.45, 1), (7.90, 2), (7.47, 3), (7.39, 2), (7.22, 3)],
    "water": [(1.56, 2)],
    "TMS": [(0.00, 12)],
}

SFO1 = 400.13      # MHz
SW_HZ = 8000.0     # spectral width, Hz (20 ppm)
O1P = 5.0          # carrier, ppm
TD = 16384         # complex points


def simulate_fid(amounts: dict, linewidth_hz=1.0, noise=0.002, p0_error_deg=0.0,
                 shift_error_ppm=0.0, rng=None) -> np.ndarray:
    """Make a complex FID for a mixture. ``amounts`` maps species name to
    concentration (arbitrary units). Each line is a decaying cosine at the
    right frequency; their sum is the FID, exactly as in a real experiment."""
    rng = np.random.default_rng() if rng is None else rng
    t = np.arange(TD) / SW_HZ
    fid = np.zeros(TD, dtype=complex)
    for name, conc in amounts.items():
        for ppm, n_h in SPECIES[name]:
            freq = (ppm + shift_error_ppm - O1P) * SFO1           # Hz from carrier
            # Bruker FIDs, as read by nmrglue, rotate "backwards" (exp(-i*w*t)),
            # which puts high ppm on the left after nmrglue's FFT. Mimic that.
            fid += conc * n_h * np.exp(-2j * np.pi * freq * t - np.pi * linewidth_hz * t)
    fid *= np.exp(1j * np.deg2rad(p0_error_deg))
    fid += noise * (rng.standard_normal(TD) + 1j * rng.standard_normal(TD))
    return fid


def write_bruker_1d(exp_folder: str | Path, fid: np.ndarray, date: int, scale=1e6):
    """Write ``fid`` and ``acqus`` in Bruker format (32-bit integers,
    real/imaginary interleaved) so nmrglue reads it like real data."""
    exp_folder = Path(exp_folder)
    os.makedirs(exp_folder, exist_ok=True)
    params = {
        "TD": 2 * TD, "SW_h": SW_HZ, "SW": SW_HZ / SFO1, "SFO1": SFO1,
        "BF1": SFO1, "O1": O1P * SFO1, "BYTORDA": 0, "DTYPA": 0,
        "GRPDLY": 0, "DECIM": 1, "DSPFVS": 20, "DATE": int(date), "NS": 8,
        "AQ_mod": 3, "NUC1": "<1H>", "PULPROG": "<zg30>", "SOLVENT": "<CDCl3>",
    }
    with open(exp_folder / "acqus", "w") as f:
        f.write("##TITLE= Parameter file, synthetic data\n##JCAMPDX= 5.0\n")
        f.write("##DATATYPE= Parameter Values\n##ORIGIN= insitu_nmr.synthetic\n")
        for k, v in params.items():
            f.write(f"##${k}= {v}\n")
        f.write("##END=\n")
    raw = np.empty(2 * TD, dtype="<i4")
    raw[0::2] = np.round(fid.real * scale)
    raw[1::2] = np.round(fid.imag * scale)
    raw.tofile(exp_folder / "fid")


def make_imine_series(out_folder: str | Path, n_spectra=20, interval_s=300,
                      k_per_min=0.02, start_date=1_765_000_000, seed=0,
                      p0_error_deg=15.0, shift_error_ppm=0.01):
    """Write a fake imine-formation time series to ``out_folder/1, 2, ...``.

    Returns the true conversion at each time point, so tests can check that
    the analysis gets it back.
    """
    rng = np.random.default_rng(seed)
    truth = []
    for i in range(n_spectra):
        t_min = i * interval_s / 60
        x = 1 - np.exp(-k_per_min * t_min)                   # conversion
        amounts = {"benzaldehyde": 1 - x, "aniline": 1 - x, "imine": x,
                   "water": x, "TMS": 0.05}
        fid = simulate_fid(amounts, p0_error_deg=p0_error_deg,
                           shift_error_ppm=shift_error_ppm, rng=rng)
        write_bruker_1d(Path(out_folder) / str(i + 1), fid, start_date + i * interval_s)
        truth.append((t_min, x))
    return np.array(truth)


def write_bruker_pdata(exp_folder: str | Path, ppm: np.ndarray, spec: np.ndarray,
                       procno: int = 1):
    """Write a processed spectrum as TopSpin does (``pdata/<procno>/1r`` and
    ``procs``). Used to test reading TopSpin-processed data."""
    pdir = Path(exp_folder) / "pdata" / str(procno)
    os.makedirs(pdir, exist_ok=True)
    si = len(spec)
    sw_ppm = (ppm[0] - ppm[-1]) * si / (si - 1)
    nc = int(np.floor(np.log2(np.abs(spec).max() / 2**29))) if np.abs(spec).max() > 2**29 else 0
    params = {"SI": si, "OFFSET": float(ppm[0]), "SW_p": sw_ppm * SFO1, "SF": SFO1,
              "BYTORDP": 0, "DTYPP": 0, "NC_proc": nc, "FT_mod": 6}
    with open(pdir / "procs", "w") as f:
        f.write("##TITLE= Parameter file, synthetic data\n##JCAMPDX= 5.0\n")
        for k, v in params.items():
            f.write(f"##${k}= {v}\n")
        f.write("##END=\n")
    np.round(spec / 2.0**nc).astype("<i4").tofile(pdir / "1r")
