"""Running the analysis on a whole reaction series.

For each spectrum in the series: read it, process it (or take TopSpin's
processed version), integrate the regions in the config, and record the
time it was acquired. The result is a table (pandas DataFrame) with one row
per spectrum, which can be saved as CSV and opened in Excel or Origin.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from . import integration, io, processing


def process_experiment(exp_folder, settings: dict):
    """Return ``(ppm, spectrum, dic)`` for one EXPNO folder using ``settings``
    (the ``[processing]`` section of the config file)."""
    dic, fid = io.read_fid(exp_folder)
    if settings.get("use_topspin_processing", False):
        ppm, spec = io.read_processed(exp_folder, settings.get("procno", 1))
    else:
        ppm, spec = processing.process_fid(
            dic, fid,
            lb=settings.get("lb", 0.3),
            zero_fill=settings.get("zero_fill", 2),
            p0=settings.get("p0"), p1=settings.get("p1"),
            baseline_order=settings.get("baseline_order", 3),
            ref_ppm=settings.get("ref_ppm", 0.0),
            ref_window=settings.get("ref_window", 0.2),
        )
    return ppm, spec, dic


def analyse_series(series_folder, regions: dict, product: str,
                   starting_material: str, settings: dict | None = None) -> pd.DataFrame:
    """Integrate every spectrum in ``series_folder`` and compute conversion.

    Columns of the returned table: ``expno``, ``time_min`` (minutes since
    the first spectrum), one column per region (integral per proton), and
    ``conversion`` (0 = no product, 1 = complete).
    """
    settings = settings or {}
    rows = []
    for exp in io.find_experiments(series_folder):
        ppm, spec, dic = process_experiment(exp, settings)
        per_h = integration.integrate_regions(ppm, spec, regions)
        rows.append({
            "expno": int(exp.name),
            "time": io.acquisition_time(dic),
            **per_h,
            "conversion": integration.conversion(per_h, product, starting_material),
        })
    df = pd.DataFrame(rows)
    df.insert(1, "time_min", (df["time"] - df["time"].iloc[0]).dt.total_seconds() / 60)
    return df.drop(columns="time")


def save_results(df: pd.DataFrame, out_folder) -> Path:
    out = Path(out_folder)
    out.mkdir(parents=True, exist_ok=True)
    path = out / "conversion_vs_time.csv"
    df.to_csv(path, index=False)
    return path
