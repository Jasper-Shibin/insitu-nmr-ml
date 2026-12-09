"""Analyse one reaction series described by a config file.

    python scripts/analyse_series.py config/imine_example.toml

Writes to the output folder in the config:
    conversion_vs_time.csv   one row per spectrum
    conversion_vs_time.png   conversion with the first-order fit
    regions_stack.png        the integration windows in every spectrum, to
                             check by eye that the windows are sensible
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from insitu_nmr import config, io, kinetics, timeseries  # noqa: E402


def main(config_path):
    cfg = config.load_config(config_path)
    series = cfg["data"]["series_folder"]
    out = Path(config_path).parent / cfg["data"].get("output_folder", "../results")
    out = out.resolve()
    regions = cfg["regions"]
    rx = cfg["reaction"]
    settings = cfg.get("processing", {})

    print(f"Reading series from {series}")
    df = timeseries.analyse_series(series, regions, rx["product"],
                                   rx["starting_material"], settings)
    csv = timeseries.save_results(df, out)
    print(df.round(4).to_string(index=False))
    print(f"\nTable saved to {csv}")

    fit = kinetics.fit_first_order(df["time_min"], df["conversion"])
    print(f"First-order fit: k = {fit['k_per_min']:.4g} +/- {fit['k_err']:.2g} /min, "
          f"final conversion = {fit['x_max']:.3f}, half-life = {fit['half_life_min']:.1f} min")

    # Plot 1: conversion vs time
    t = np.linspace(0, df["time_min"].max(), 200)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(df["time_min"], df["conversion"], "o", label="measured (integrals)")
    ax.plot(t, kinetics.first_order(t, fit["k_per_min"], fit["x_max"]), "-",
            label=f"first-order fit, k = {fit['k_per_min']:.3g} /min")
    ax.set_xlabel("time (min)")
    ax.set_ylabel("conversion")
    ax.set_ylim(-0.05, 1.05)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "conversion_vs_time.png", dpi=150)

    # Plot 2: every spectrum around each integration window
    exps = io.find_experiments(series)
    fig, axes = plt.subplots(1, len(regions), figsize=(4 * len(regions), 4))
    axes = np.atleast_1d(axes)
    cmap = plt.get_cmap("viridis")
    for i, exp in enumerate(exps):
        ppm, spec, _ = timeseries.process_experiment(exp, settings)
        for ax, (name, r) in zip(axes, regions.items()):
            lo, hi = sorted(r["window"])
            pad = 0.1
            sel = (ppm > lo - pad) & (ppm < hi + pad)
            ax.plot(ppm[sel], spec[sel], color=cmap(i / max(len(exps) - 1, 1)), lw=0.8)
    for ax, (name, r) in zip(axes, regions.items()):
        lo, hi = sorted(r["window"])
        ax.axvspan(lo, hi, color="grey", alpha=0.2)
        ax.set_title(f"{name} ({lo}-{hi} ppm)")
        ax.set_xlabel("ppm")
        ax.invert_xaxis()
    axes[0].set_ylabel("intensity (early = purple, late = yellow)")
    fig.tight_layout()
    fig.savefig(out / "regions_stack.png", dpi=150)
    print(f"Plots saved to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python scripts/analyse_series.py <config.toml>")
    main(sys.argv[1])
