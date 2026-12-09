"""Write a fake imine-formation time series in Bruker format.

    python scripts/make_synthetic_data.py            -> data/synthetic_imine/1..20
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from insitu_nmr import synthetic  # noqa: E402

out = Path(__file__).resolve().parents[1] / "data" / "synthetic_imine"
truth = synthetic.make_imine_series(out, n_spectra=20, interval_s=300, k_per_min=0.02)
print(f"Wrote {len(truth)} spectra to {out}")
print("True rate constant k = 0.02 per min (half-life 34.7 min)")
