import numpy as np
import pytest

from insitu_nmr import integration, kinetics, mixture_fit, shift_prediction, timeseries
from conftest import REGIONS


def test_integral_of_known_peak():
    ppm = np.linspace(11, -1, 20000)
    g = 0.002
    spec = 5 * (g / np.pi) / ((ppm - 4) ** 2 + g ** 2)      # Lorentzian with area 5
    assert integration.integrate(ppm, spec, (3.5, 4.5)) == pytest.approx(5, rel=0.01)


def test_conversion_ratio():
    assert integration.conversion({"p": 3.0, "s": 1.0}, "p", "s") == pytest.approx(0.75)


def test_series_conversion_matches_truth(series):
    folder, truth = series
    df = timeseries.analyse_series(folder, REGIONS, "imine", "aldehyde")
    assert np.allclose(df["time_min"], truth[:, 0])
    assert np.allclose(df["conversion"], truth[:, 1], atol=0.01)


def test_first_order_fit_recovers_rate_constant(series):
    folder, _ = series
    df = timeseries.analyse_series(folder, REGIONS, "imine", "aldehyde")
    fit = kinetics.fit_first_order(df["time_min"], df["conversion"])
    assert fit["k_per_min"] == pytest.approx(0.02, rel=0.05)


def test_mixture_fit_recovers_fractions():
    ppm = np.linspace(11, 5, 6000)
    peaks = {n: shift_prediction.predict_1h(s) for n, s in
             [("ald", "O=Cc1ccccc1"), ("imine", "C(=Nc1ccccc1)c1ccccc1")]}
    # "Measured" spectrum: 30 % aldehyde, 70 % imine, with the real peaks
    # 0.02 ppm away from the predictions.
    shifted = {n: [(s + 0.02, h) for s, h in p] for n, p in peaks.items()}
    obs = 0.3 * mixture_fit.lorentzian_spectrum(ppm, shifted["ald"]) + \
        0.7 * mixture_fit.lorentzian_spectrum(ppm, shifted["imine"])
    res = mixture_fit.fit_mixture(ppm, obs, peaks)
    assert res["fractions"]["ald"] == pytest.approx(0.3, abs=0.02)
    assert res["fractions"]["imine"] == pytest.approx(0.7, abs=0.02)
    assert res["residual_fraction"] < 0.05


def test_compare_predictions():
    out = shift_prediction.compare_predictions([10.0, 5.0], [10.05, 8.4])
    assert out[0][2] == pytest.approx(0.05)
    assert out[1][1] is None
