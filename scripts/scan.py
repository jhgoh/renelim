#!/usr/bin/env python
"""Asimov (s=0) Delta chi^2 on the (dm41, sin14) grid: raster and 2D."""
import argparse

import numpy as np

from renelim import stats
from renelim.config import load_config
from renelim.model import make_models
from renelim.templates import load_templates

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-c", "--config", default="config.yaml")
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("-o", "--output", default="results/scan.npz")
args = ap.parse_args()

cfg = load_config(args.config)
tpl = load_templates(args.templates)
stats.set_backend()
models = make_models(tpl, cfg["systematics"]["norm"])
data = stats.asimov_null(models[0])
res = stats.scan_grid(data, models, tpl["sin14"])
np.savez_compressed(args.output, dm41=tpl["dm41"], sin14=tpl["sin14"], data=data, **res)
print(f"saved {args.output}; max |shat| = {np.abs(res['shat']).max():.2e}")
