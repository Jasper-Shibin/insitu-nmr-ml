"""Integrating ppm windows.

An integral is just the area under the spectrum between two ppm values,
the same as dragging an integral region in TopSpin. Dividing by the number
of protons the signal represents gives a number proportional to the
concentration of that molecule, which is what lets us compare a 1H aldehyde
signal with a 1H imine signal (or a 3H methyl with a 2H CH2).
"""

from __future__ import annotations

import numpy as np


def integrate(ppm, spec, window: tuple[float, float]) -> float:
    """Area of ``spec`` between the two ppm values in ``window`` (any order)."""
    lo, hi = sorted(window)
    sel = (ppm >= lo) & (ppm <= hi)
    if sel.sum() < 2:
        raise ValueError(f"Integration window {window} contains fewer than 2 points")
    x, y = ppm[sel], spec[sel]
    order = np.argsort(x)
    return float(np.trapezoid(y[order], x[order]))


def integrate_regions(ppm, spec, regions: dict) -> dict:
    """Integrate several named regions and divide each by its proton count.

    ``regions`` looks like::

        {"aldehyde": {"window": [9.9, 10.1], "n_protons": 1},
         "imine":    {"window": [8.35, 8.55], "n_protons": 1}}

    Returns ``{"aldehyde": value_per_H, "imine": value_per_H}``.
    """
    out = {}
    for name, r in regions.items():
        out[name] = integrate(ppm, spec, r["window"]) / r.get("n_protons", 1)
    return out


def conversion(per_h: dict, product: str, starting_material: str) -> float:
    """Fraction of starting material turned into product, from per-proton
    integrals: product / (product + starting material).

    This ratio does not depend on receiver gain, number of scans or shimming
    drift, because both signals come from the same spectrum.
    """
    p, s = per_h[product], per_h[starting_material]
    total = p + s
    return float(p / total) if total != 0 else float("nan")
