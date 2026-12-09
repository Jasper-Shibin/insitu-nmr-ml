"""Fitting candidate spectra to a crude spectrum.

Idea (simplified from Venetos, Hartwig & Persson, J. Chem. Inf. Model. 2024,
"nmrmix"): for every molecule that might be in the tube (starting materials,
expected product, possible by-products) we draw what its 1H spectrum should
look like from predicted shifts. Then we ask: what mix of these
candidate spectra best reproduces the measured spectrum? The answer is an
amount for each candidate. A large amount of product and a small leftover
(residual) means the reaction worked as expected; a large residual means
there is something in the tube we did not think of.

This first version uses non-negative least squares (amounts cannot be
negative) and allows each candidate to shift as a whole by a small amount,
because predicted shifts are never exact. The full Bayesian version from the
paper (which also gives uncertainties) is a later step.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import nnls


def lorentzian_spectrum(ppm, peaks, linewidth_ppm=0.005):
    """Draw a spectrum from a list of ``(shift_ppm, n_protons)``. Each peak
    has area ``n_protons`` so heights are comparable between molecules."""
    g = linewidth_ppm / 2
    spec = np.zeros_like(ppm, dtype=float)
    for shift, n_h in peaks:
        spec += n_h * (g / np.pi) / ((ppm - shift) ** 2 + g ** 2)
    return spec


def fit_mixture(ppm, observed, candidates: dict, linewidth_ppm=0.005,
                max_offset_ppm=0.05, offset_step_ppm=0.005, region=None):
    """Find the amount of each candidate in ``observed``.

    ``candidates`` maps a name to its peak list ``[(shift_ppm, n_protons), ...]``.
    Each candidate may slide by up to ``max_offset_ppm`` to cover prediction
    error. ``region`` = (low, high) ppm limits the fit, e.g. to skip solvent.

    Returns a dict with ``amounts`` (name -> amount, comparable between
    candidates because each is per proton), ``fractions`` (amounts scaled to
    sum to 1), ``offsets`` (best shift for each candidate), and
    ``residual_fraction`` (share of the signal left unexplained).
    """
    ppm = np.asarray(ppm, float)
    observed = np.asarray(observed, float)
    sel = np.ones_like(ppm, bool) if region is None else \
        (ppm >= min(region)) & (ppm <= max(region))
    x, y = ppm[sel], observed[sel]
    names = list(candidates)
    offsets = {n: 0.0 for n in names}
    grid = np.arange(-max_offset_ppm, max_offset_ppm + 1e-12, offset_step_ppm)

    def design(offs):
        return np.column_stack([
            lorentzian_spectrum(x, [(s + offs[n], h) for s, h in candidates[n]], linewidth_ppm)
            for n in names])

    # Coordinate search: improve one candidate's offset at a time.
    for _ in range(3):
        for n in names:
            best = None
            for d in grid:
                trial = {**offsets, n: d}
                coef, rnorm = nnls(design(trial), y)
                if best is None or rnorm < best[0]:
                    best = (rnorm, d)
            offsets[n] = best[1]
    A = design(offsets)
    coef, rnorm = nnls(A, y)
    fit = A @ coef
    total = coef.sum()
    return {
        "amounts": dict(zip(names, coef)),
        "fractions": {n: (c / total if total > 0 else np.nan) for n, c in zip(names, coef)},
        "offsets": offsets,
        "residual_fraction": float(np.sum(np.abs(y - fit)) / np.sum(np.abs(y))),
        "fit": (x, fit),
    }
