"""Fits, Delta chi^2 scans and Feldman-Cousins toys.

Test statistic at a grid point (s0, dm_i) for data x:
  dchi2 = 2NLL(x | s0, dm_i, nuisances profiled)
        - min_j 2NLL(x | s free in [0,1], dm_j, nuisances profiled)
The global minimum runs over the dm41 grid ("2D" scan). The raster variant
replaces it by the minimum at the same dm_i.
"""
import logging

import numpy as np
import pyhf

from .model import POI

logging.getLogger("pyhf").setLevel(logging.CRITICAL)

# Fits where Migrad did not converge; the returned 2NLL is then the lowest value
# seen over retries, i.e. 2NLL at an actual parameter point (an upper bound).
FAILED_FITS = {"n": 0}


def set_backend(tolerance=0.01):
    """Minuit via pyhf; EDM goal = 0.002 * tolerance (errordef 1 for 2NLL)."""
    pyhf.set_backend("numpy", pyhf.optimize.minuit_optimizer(tolerance=tolerance))


def _robust(call, model, poi_inits):
    cands = []
    for s_init in poi_inits:
        init = model.config.suggested_init()
        init[model.config.poi_index] = s_init
        try:
            pars, t = call(init)
            return np.asarray(pars), float(t)
        except pyhf.exceptions.FailedMinimization as e:
            r = e.result
            cands.append((float(r.fun), np.array(list(r.x), dtype=float)))
    FAILED_FITS["n"] += 1
    t, pars = min(cands, key=lambda c: c[0])
    return pars, t


def fit_free(data, model):
    return _robust(lambda init: pyhf.infer.mle.fit(
        data, model, init_pars=init, return_fitted_val=True), model, (0.0, 0.03, 0.3))


def fit_fixed(s0, data, model):
    return _robust(lambda init: pyhf.infer.mle.fixed_poi_fit(
        s0, data, model, init_pars=init, return_fitted_val=True), model, (s0,))


def asimov_null(model):
    """Asimov data (main + aux) for s = 0 at nominal nuisances."""
    pars = model.config.suggested_init()
    pars[model.config.poi_index] = 0.0
    return np.asarray(model.expected_data(pars))


def scan_grid(data, models, sin14):
    """2NLL on the (dm41, sin14) grid plus free fits per dm41."""
    nll = np.zeros((len(models), len(sin14)))
    free = np.zeros(len(models))
    shat = np.zeros(len(models))
    for i, m in enumerate(models):
        p, free[i] = fit_free(data, m)
        shat[i] = p[m.config.poi_index]
        for j, s in enumerate(sin14):
            nll[i, j] = fit_fixed(s, data, m)[1]
    # a fixed fit can land marginally below the free one; keep min consistent
    free = np.minimum(free, nll.min(axis=1))
    return {"nll": nll, "free": free, "shat": shat,
            "dchi2_2d": nll - free.min(), "dchi2_raster": nll - free[:, None]}


def fc_point(data, models, idm, s0, ntoys, rng_seed, fixed_only_raster=False):
    """FC toy distributions of dchi2 at (s0, dm_idm), profile construction.

    Toys are thrown from the model with nuisances at their conditional MLE
    on `data`; auxiliary data are resampled as well. Returns arrays of
    dchi2_2d and dchi2_raster over toys.
    """
    m = models[idm]
    pars_c, _ = fit_fixed(s0, data, m)
    np.random.seed(rng_seed)  # pyhf numpy backend samples with np.random
    toys = np.asarray(m.make_pdf(pyhf.tensorlib.astensor(pars_c)).sample((ntoys,)))
    d2, dr = np.empty(ntoys), np.empty(ntoys)
    for t, x in enumerate(toys):
        t_fix = fit_fixed(s0, x, m)[1]
        t_own = min(fit_free(x, m)[1], t_fix)
        dr[t] = t_fix - t_own
        if fixed_only_raster:
            d2[t] = np.nan
            continue
        best = t_own
        for j, mj in enumerate(models):
            if j != idm:
                best = min(best, fit_free(x, mj)[1])
        d2[t] = t_fix - best
    return d2, dr
