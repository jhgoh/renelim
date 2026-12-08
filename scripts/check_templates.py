#!/usr/bin/env python
"""Interpolation error of D(dm41) between template grid points.

At the log-midpoints of randomly chosen grid intervals, the exact D is
compared with the interpolated one. The figure of merit is
  chi2 = sum_bins (D_interp - D_exact)^2 / T0     (at s = 1),
i.e. the dchi2 the interpolation error would cause at s = 1; it scales as s^2.
"""
import argparse

import numpy as np

from renelim.config import load_config
from renelim.likelihood import TemplateSet
from renelim.templates import DeficitTemplates, load_templates

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-c", "--config", default="config.yaml")
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("-n", type=int, default=200)
args = ap.parse_args()

ts = TemplateSet(load_templates(args.templates))
dt = DeficitTemplates(load_config(args.config))
rng = np.random.default_rng(3)
i = np.sort(rng.choice(len(ts.dm) - 1, args.n, replace=False))
mid = np.sqrt(ts.dm[i] * ts.dm[i + 1])
exact = dt.D(mid)[0]
interp = ts.D_at(mid)[0]
chi2 = np.sum((interp - exact) ** 2 / ts.T0[0], axis=1)
rel = np.max(np.abs(interp - exact), axis=1) / np.max(np.abs(exact), axis=1)
for lo, hi in ((0.05, 0.3), (0.3, 1), (1, 3), (3, 10)):
    m = (mid >= lo) & (mid < hi)
    print(f"dm41 {lo:>4}-{hi:<3}: max chi2(s=1) {chi2[m].max():.2e}  max rel {rel[m].max():.2e}")
print(f"overall max chi2(s=1) = {chi2.max():.2e} at dm41 = {mid[chi2.argmax()]:.3g}; "
      f"at s = 0.1: {0.01 * chi2.max():.2e}")
