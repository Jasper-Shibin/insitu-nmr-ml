"""Turning a raw FID into a clean, referenced 1H spectrum.

The steps are the ones you would do in TopSpin (``em``, ``ft``, ``apk``,
``abs``, referencing), written out in Python so they are identical for
every spectrum in a series:

1. remove the Bruker digital filter (the "group delay" at the start of the FID)
2. exponential line broadening (``lb``, in Hz), like ``em``
3. zero filling, like increasing SI
4. Fourier transform, like ``ft``
5. phase correction: either your own p0/p1 (from TopSpin) or automatic
6. baseline correction with a low-order polynomial, like ``abs``
7. referencing: shift the ppm axis so a known peak (TMS, solvent) sits at
   its literature value
"""

from __future__ import annotations

import nmrglue as ng
import numpy as np
from scipy.optimize import minimize


def ppm_axis(dic, n_points: int) -> np.ndarray:
    """ppm value of every point of a spectrum of ``n_points`` points,
    from the acquisition parameters (SW_h, SFO1, O1). Left (high ppm) first."""
    acq = dic["acqus"]
    sw_hz = float(acq["SW_h"])
    sfo1 = float(acq["SFO1"])                 # spectrometer frequency, MHz
    o1p = float(acq["O1"]) / sfo1             # carrier position, ppm
    sw_ppm = sw_hz / sfo1
    # point 0 is the left edge (carrier + SW/2), last point the right edge
    return o1p + sw_ppm / 2 - np.arange(n_points) * sw_ppm / n_points


def fid_to_spectrum(dic, fid, lb: float = 0.3, zero_fill: int = 2):
    """Steps 1-4: digital filter, line broadening, zero filling, FT.

    Returns ``(ppm, complex_spectrum)``. The spectrum is still unphased.
    """
    fid = ng.bruker.remove_digital_filter(dic, fid)
    sw_hz = float(dic["acqus"]["SW_h"])
    t = np.arange(fid.shape[-1]) / sw_hz
    fid = fid * np.exp(-np.pi * lb * t)          # exponential window, lb in Hz
    n = int(2 ** np.ceil(np.log2(fid.shape[-1] * zero_fill)))
    fid = ng.proc_base.zf_size(fid, n)
    spec = ng.proc_base.fft(fid)
    return ppm_axis(dic, n), spec


def auto_phase(spec, fit_p1: bool = True):
    """Find p0 and p1 (degrees) automatically.

    A correctly phased 1H spectrum has (almost) no negative intensity, so we
    try phase values and keep the one that leaves the least area below the
    baseline. First a coarse scan of p0 from -180 to 180 degrees, then a fine
    adjustment of p0 (and p1, unless ``fit_p1=False``).
    """
    s = spec / np.abs(spec).max()

    def negative_area(p0, p1=0.0):
        r = np.real(ng.proc_base.ps(s, p0=p0, p1=p1))
        r = r - np.median(r)              # ignore a constant baseline offset
        return np.sum(np.minimum(r, 0) ** 2)

    grid = np.arange(-180, 180, 1.0)
    p0 = grid[int(np.argmin([negative_area(g) for g in grid]))]
    if fit_p1:
        res = minimize(lambda x: negative_area(x[0], x[1]), [p0, 0.0], method="Nelder-Mead")
        return float(res.x[0]), float(res.x[1])
    res = minimize(lambda x: negative_area(x[0]), [p0], method="Nelder-Mead")
    return float(res.x[0]), 0.0


def phase(spec, p0: float | None = None, p1: float | None = None):
    """Step 5: phase correction.

    If you give ``p0`` and ``p1`` (degrees) they are applied as they are.
    Otherwise they are found automatically with :func:`auto_phase`.
    Returns the real (absorptive) part.

    Note: nmrglue's phase sign convention is not identical to TopSpin's
    PHC0/PHC1, so values copied from TopSpin may need a sign change. Check
    with a plot the first time.
    """
    if p0 is None and p1 is None:
        p0, p1 = auto_phase(spec)
    return np.real(ng.proc_base.ps(spec, p0=p0 or 0.0, p1=p1 or 0.0))


def baseline_correct(ppm, spec, order: int = 3, n_iter: int = 20):
    """Step 6: subtract a smooth polynomial baseline.

    The baseline is found by repeatedly fitting a polynomial and throwing
    away points that sit clearly above it (peaks), so only the flat,
    signal-free parts end up deciding where the baseline is.
    """
    x = (ppm - ppm.mean()) / (ppm.max() - ppm.min())   # rescale for a stable fit
    mask = np.ones_like(spec, dtype=bool)
    for _ in range(n_iter):
        coeffs = np.polyfit(x[mask], spec[mask], order)
        base = np.polyval(coeffs, x)
        resid = spec - base
        noise = 1.4826 * np.median(np.abs(resid[mask] - np.median(resid[mask])))
        new_mask = resid < 3 * noise
        if np.array_equal(new_mask, mask):
            break
        mask = new_mask
    return spec - base


def reference(ppm, spec, expected_ppm: float = 0.0, search_window: float = 0.2):
    """Step 7: find the tallest point within ``expected_ppm +/- search_window``
    (e.g. TMS at 0.00 or CHCl3 at 7.26) and shift the whole ppm axis so it
    lands exactly on ``expected_ppm``. Returns the corrected ppm axis."""
    sel = np.abs(ppm - expected_ppm) <= search_window
    if not sel.any():
        raise ValueError(f"No points within {search_window} ppm of {expected_ppm}")
    found = ppm[sel][np.argmax(spec[sel])]
    return ppm - (found - expected_ppm)


def process_fid(dic, fid, lb=0.3, zero_fill=2, p0=None, p1=None,
                baseline_order=3, ref_ppm=0.0, ref_window=0.2):
    """All seven steps in one call. Returns ``(ppm, real_spectrum)``.

    Set ``ref_ppm=None`` to skip referencing, ``baseline_order=None`` to skip
    baseline correction.
    """
    ppm, spec = fid_to_spectrum(dic, fid, lb=lb, zero_fill=zero_fill)
    spec = phase(spec, p0, p1)
    if baseline_order is not None:
        spec = baseline_correct(ppm, spec, order=baseline_order)
    if ref_ppm is not None:
        ppm = reference(ppm, spec, ref_ppm, ref_window)
    return ppm, spec
