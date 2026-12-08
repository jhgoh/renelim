"""Configuration and input-table loading."""
from pathlib import Path

import numpy as np
import yaml


def load_config(path="config.yaml"):
    path = Path(path)
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg["_base"] = str(path.resolve().parent)
    return cfg


def load_table(spec, base="."):
    """Load "file.yaml:name" -> (energy, values) as float arrays."""
    fname, name = spec.split(":")
    with open(Path(base) / fname) as f:
        doc = yaml.safe_load(f)
    for entry in doc["data"]:
        if entry["name"] == name:
            x = np.asarray(entry["energy"], dtype=float)
            ykey = "flux" if "flux" in entry else "xsec"
            return x, np.asarray(entry[ykey], dtype=float)
    raise KeyError(f"{name} not found in {fname}")


def make_grid(spec):
    if spec.get("log", False):
        return np.geomspace(spec["min"], spec["max"], spec["n"])
    return np.linspace(spec["min"], spec["max"], spec["n"])


def make_edges(spec):
    n = int(round((spec["max"] - spec["min"]) / spec["width"]))
    return np.linspace(spec["min"], spec["min"] + n * spec["width"], n + 1)
