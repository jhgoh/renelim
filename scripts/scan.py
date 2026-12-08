#!/usr/bin/env python
"""Asimov (s = 0) scan: adaptive dm41 points from the 90% raster limit, then
dchi2 (raster and 2D) on the (dm41, sin14) grid."""
import argparse
import time

import numpy as np

from renelim.config import load_config, make_grid
from renelim.stats import Analysis
from renelim.templates import load_templates

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-c", "--config", default="config.yaml")
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("-o", "--output", default="results/scan.npz")
args = ap.parse_args()

cfg = load_config(args.config)
sc = cfg["scan"]
A = Analysis(load_templates(args.templates), cfg["systematics"]["norm"])
data = A.asimov()
t = time.time()
dm, slim90, F0 = A.adaptive_dm(data, make_grid(sc["dm41"]), 2.706, sc["refine_tol"], sc["max_points"])
slim95 = np.array([A.limit(data, d, F0, 3.841) for d in dm])
print(f"adaptive dm41: {len(dm)} points ({time.time() - t:.0f} s)")
sin14 = np.concatenate([[0.0], make_grid(sc["sin14"])])
res = A.grid(data, dm, sin14, k=sc["candidates"])
np.savez_compressed(args.output, dm41=dm, sin14=sin14, n=data[0], aux=data[1],
                    slim90=slim90, slim95=slim95, **res)
print(f"saved {args.output}; global min - null = {res['glob'] - F0:.2e}; "
      f"fits {A.nfit}, failed {A.nfail}")
