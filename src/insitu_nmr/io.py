"""Reading Bruker data.

A Bruker dataset is a folder (the "experiment number", EXPNO, e.g. ``.../my_run/12``)
that contains:

    fid      the raw time-domain signal (1D experiment)
    ser      the raw signal for a 2D or pseudo-2D experiment
    acqus    acquisition parameters (SW, SFO1, O1, TD, DATE, ...)
    pdata/1  TopSpin's processed spectrum (1r = real part) and procs parameters

A reaction time series is usually either
  (a) many EXPNO folders (1, 2, 3, ...) each holding one 1D spectrum, or
  (b) one pseudo-2D EXPNO whose ``ser`` file holds all the FIDs one after another.
Layout (a) is supported now; (b) can be added once we see how your data are stored.
"""

from __future__ import annotations

import datetime as _dt
from pathlib import Path

import nmrglue as ng
import numpy as np


def find_experiments(series_folder: str | Path) -> list[Path]:
    """Return the EXPNO sub-folders of ``series_folder`` that contain a ``fid``,
    sorted by number (1, 2, 3, ... 10, 11 rather than 1, 10, 11, 2)."""
    folder = Path(series_folder)
    if not folder.is_dir():
        raise FileNotFoundError(f"Data folder not found: {folder}")
    exps = [p for p in folder.iterdir()
            if p.is_dir() and p.name.isdigit() and (p / "fid").exists()]
    if not exps:
        raise FileNotFoundError(
            f"No numbered experiment folders with a 'fid' file in {folder}")
    return sorted(exps, key=lambda p: int(p.name))


def read_fid(exp_folder: str | Path):
    """Read the raw FID(s) of one experiment.

    Returns ``(dic, data)``: ``dic`` holds the parameters (``dic['acqus']['SW_h']``
    etc.), ``data`` is a complex numpy array (1D for ``fid``, 2D for ``ser``,
    one row per FID).
    """
    dic, data = ng.bruker.read(str(exp_folder), read_pulseprogram=False)
    return dic, data


def read_processed(exp_folder: str | Path, procno: int = 1):
    """Read the spectrum TopSpin already processed (``pdata/<procno>/1r``).

    Use this if you prefer to phase and baseline-correct in TopSpin.
    Returns ``(ppm, spectrum)`` with ppm decreasing from left to right, like
    a normal NMR plot.
    """
    pdir = Path(exp_folder) / "pdata" / str(procno)
    dic, data = ng.bruker.read_pdata(str(pdir), scale_data=True)
    procs = dic["procs"]
    si = data.shape[-1]
    offset = float(procs["OFFSET"])          # ppm of the left-most point
    sw_ppm = float(procs["SW_p"]) / float(procs["SF"])
    ppm = offset - np.arange(si) * sw_ppm / si
    return ppm, np.asarray(data, dtype=float)


def acquisition_time(dic) -> _dt.datetime:
    """Time stamp of an experiment from the ``DATE`` parameter in acqus
    (seconds since 1970, set by TopSpin at the end of acquisition)."""
    return _dt.datetime.fromtimestamp(int(dic["acqus"]["DATE"]), tz=_dt.timezone.utc)
