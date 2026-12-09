import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from insitu_nmr import synthetic  # noqa: E402

REGIONS = {
    "aldehyde": {"window": [9.9, 10.1], "n_protons": 1},
    "imine": {"window": [8.35, 8.55], "n_protons": 1},
}


@pytest.fixture(scope="session")
def series(tmp_path_factory):
    """A small fake series: 8 spectra, 5 min apart, k = 0.02 /min."""
    folder = tmp_path_factory.mktemp("synthetic_imine")
    truth = synthetic.make_imine_series(folder, n_spectra=8, interval_s=300, k_per_min=0.02)
    return folder, truth
