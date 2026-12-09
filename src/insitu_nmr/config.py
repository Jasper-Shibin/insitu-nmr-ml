"""Reading the settings file (TOML format; see config/imine_example.toml)."""

from __future__ import annotations

import tomllib
from pathlib import Path


def load_config(path) -> dict:
    path = Path(path)
    with open(path, "rb") as f:
        cfg = tomllib.load(f)
    # Relative data paths are taken relative to the config file's folder.
    data = Path(cfg["data"]["series_folder"]).expanduser()
    if not data.is_absolute():
        data = (path.parent / data).resolve()
    cfg["data"]["series_folder"] = data
    return cfg
