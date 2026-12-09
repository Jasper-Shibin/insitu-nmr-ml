"""Example: which candidate molecules explain the last spectrum of a series?

    python scripts/example_mixture_fit.py data/synthetic_imine/20

Uses predicted (here: looked-up) 1H shifts for benzaldehyde, aniline and the
imine, draws their spectra, and finds the mix that best matches the measured
spectrum between 6 and 11 ppm.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from insitu_nmr import mixture_fit, shift_prediction, timeseries  # noqa: E402

CANDIDATES = {
    "benzaldehyde": "O=Cc1ccccc1",
    "aniline": "Nc1ccccc1",
    "imine": "C(=Nc1ccccc1)c1ccccc1",
}

exp = sys.argv[1] if len(sys.argv) > 1 else str(
    Path(__file__).resolve().parents[1] / "data" / "synthetic_imine" / "20")
ppm, spec, _ = timeseries.process_experiment(exp, {"ref_ppm": 0.0})
peaks = {name: shift_prediction.predict_1h(smi) for name, smi in CANDIDATES.items()}
# Aniline NH2 (3.6 ppm) lies outside the fitted window, so it is ignored there.
res = mixture_fit.fit_mixture(ppm, spec, peaks, linewidth_ppm=0.003, region=(6.0, 11.0))

print("Fitted mole fractions (6-11 ppm):")
for name, f in res["fractions"].items():
    print(f"  {name:13s} {f:6.3f}   (shifted by {res['offsets'][name]:+.3f} ppm)")
print(f"Unexplained signal: {100 * res['residual_fraction']:.1f} %")
