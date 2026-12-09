"""Fitting a simple rate law to conversion vs time.

For a first-order (or pseudo-first-order) reaction the conversion follows

    conversion(t) = x_max * (1 - exp(-k * t))

``k`` is the rate constant (per minute here) and ``x_max`` the final
conversion (less than 1 if the reaction reaches an equilibrium, which imine
formation often does because water is not removed in the tube).
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import curve_fit


def first_order(t, k, x_max):
    return x_max * (1 - np.exp(-k * t))


def fit_first_order(time_min, conversion):
    """Least-squares fit. Returns a dict with ``k_per_min``, ``x_max``,
    their standard errors and the half-life in minutes."""
    t = np.asarray(time_min, float)
    y = np.asarray(conversion, float)
    p, cov = curve_fit(first_order, t, y, p0=[1 / max(t.max(), 1e-9), 1.0],
                       bounds=([0, 0], [np.inf, 1.5]))
    err = np.sqrt(np.diag(cov))
    return {"k_per_min": p[0], "k_err": err[0], "x_max": p[1], "x_max_err": err[1],
            "half_life_min": np.log(2) / p[0] if p[0] > 0 else np.inf}
