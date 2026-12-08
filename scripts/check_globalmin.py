#!/usr/bin/env python
"""Compare Analysis.global_min with brute force: Minuit free fits on every
`--stride`-th template dm41 point, then Brent with Minuit fits around the
best few grid minima."""
import argparse

import numpy as np
from scipy.optimize import minimize_scalar

from renelim.config import load_config
from renelim.stats import Analysis
from renelim.templates import load_templates

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-c", "--config", default="config.yaml")
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("--ntoys", type=int, default=20)
ap.add_argument("--stride", type=int, default=2)
ap.add_argument("--points", default="0:1,0.01:0.3,0.01:1,0.02:3,0.1:6,0.3:0.1")
args = ap.parse_args()

cfg = load_config(args.config)
A = Analysis(load_templates(args.templates), cfg["systematics"]["norm"])
k = cfg["scan"]["candidates"]
dm_grid = A.tset.dm[::args.stride]
rng = np.random.default_rng(7)
worst = 0.0
for pt in args.points.split(","):
    s0, dm0 = map(float, pt.split(":"))
    diffs = []
    for x in A.sample(np.array([0.0, s0, 0.0]), dm0, args.ntoys, rng):
        fast, dm_f, _ = A.global_min(x, k=k)
        F = np.array([A.fit(x, d)[0] for d in dm_grid])
        best = min(F.min(), A.fit_null(x)[0])
        pad = np.concatenate([[np.inf], F, [np.inf]])
        loc = np.flatnonzero((F <= pad[:-2]) & (F <= pad[2:]))
        for i in loc[np.argsort(F[loc])][:k]:
            lo, hi = np.log(dm_grid[max(i - 1, 0)]), np.log(dm_grid[min(i + 1, len(dm_grid) - 1)])
            r = minimize_scalar(lambda ld: A.fit(x, float(np.exp(ld)))[0], bounds=(lo, hi),
                                method="bounded", options={"xatol": 1e-4})
            best = min(best, r.fun)
        diffs.append(fast - best)
    d = np.array(diffs)
    worst = max(worst, d.max())
    print(f"s0={s0:<5g} dm0={dm0:<4g}  fast-brute: median {np.median(d):+.2e}  "
          f"max {d.max():+.2e}  min {d.min():+.2e}  (>0.01: {np.sum(d > 0.01)}/{len(d)})", flush=True)
print(f"worst excess of fast minimum: {worst:.3g}; fits {A.nfit}, failed {A.nfail}")
