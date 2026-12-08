"""Fits, dm41 profiling, Asimov scan, FC toys and pseudo-experiments.

All likelihood values and fits come from pyhf (numpy backend, Minuit):
one HistFactory model per dm41 (renelim.model), built on demand from the
templates interpolated in log dm41 and cached.

Test statistic at (s0, dm) for data x:
  dchi2_2d(s0, dm)     = 2NLL(x | s0, dm) - min over (s, dm') of 2NLL(x | s, dm')
  dchi2_raster(s0, dm) = 2NLL(x | s0, dm) - min over s of 2NLL(x | s, dm)
nuisances always profiled, s in [0, 1], dm' over the template range.

The minimum over dm' is found in three steps:
  1. at the s = 0 fit, a quadratic (Gauss-Newton) approximation of 2NLL,
     profiled over s and nuisances, is evaluated on the whole template grid
     (a search aid only; it takes the escale shift of the deficit as linear);
  2. its lowest `k` local minima are refined in log dm (Brent, same
     approximation) and fitted with pyhf;
  3. Brent with pyhf fits over the basin of the best one. A second pass
     expands around the best fit. The minimum of all fits on the data is taken.
scripts/check_globalmin.py compares this with brute-force fits.
"""
import logging
from collections import OrderedDict

import numpy as np
import pyhf
from scipy.optimize import brentq, minimize_scalar

from .model import make_model
from .templates import TemplateSet

logging.getLogger("pyhf").setLevel(logging.CRITICAL)

PAR_NAMES = ("escale", "s", "norm")
IES, IS, INORM = 0, 1, 2
S_INITS = (0.0, 0.03, 0.3)


class Analysis:
    def __init__(self, tpl, norm, tol=0.01, cache=512):
        self.tset = TemplateSet(tpl)
        self.T0 = self.tset.T0
        self.norm = norm
        self.nfail = 0
        self.nfit = 0
        self._models = OrderedDict()
        self._cache = cache
        pyhf.set_backend("numpy", pyhf.optimize.minuit_optimizer(tolerance=tol))
        assert tuple(self.model(1.0).config.par_order) == PAR_NAMES

    # ---------------- model
    def model(self, dm):
        """pyhf model at dm41 (templates interpolated in log dm), cached."""
        key = float(dm)
        m = self._models.get(key)
        if m is None:
            m = make_model(self.T0, self.tset.D_at(key), self.norm)
            self._models[key] = m
            if len(self._models) > self._cache:
                self._models.popitem(last=False)
        else:
            self._models.move_to_end(key)
        return m

    def expected(self, pars, dm):
        return np.asarray(self.model(dm).expected_actualdata(np.asarray(pars, float)))

    def asimov(self, s=0.0, dm=1.0):
        return self.expected([0.0, s, 0.0], dm), np.zeros(2)

    def sample(self, pars, dm, ntoys, rng):
        """Toys (main, aux): Poisson main data, aux ~ N(nuisance, 1), as the
        pyhf model pdf; own generator for reproducible seeds."""
        lam = self.expected(pars, dm)
        n = rng.poisson(lam, size=(ntoys, lam.size)).astype(float)
        aux = rng.normal(np.array([pars[IES], pars[INORM]]), 1.0, size=(ntoys, 2))
        return list(zip(n, aux))

    # ---------------- fits
    def fit(self, data, dm, s=None, s_inits=S_INITS):
        """(2NLL, pars) at fixed dm; s fixed if given, else free in [0, 1]."""
        m = self.model(dm)
        x = np.concatenate(data)
        cands = []
        for si in ((s,) if s is not None else s_inits):
            init = m.config.suggested_init()
            init[IS] = si
            try:
                self.nfit += 1
                if s is None:
                    pars, F = pyhf.infer.mle.fit(x, m, init_pars=init, return_fitted_val=True)
                else:
                    pars, F = pyhf.infer.mle.fixed_poi_fit(s, x, m, init_pars=init,
                                                           return_fitted_val=True)
                return float(F), np.asarray(pars)
            except pyhf.exceptions.FailedMinimization as e:
                cands.append((float(e.result.fun), np.asarray(e.result.x, dtype=float)))
        self.nfail += 1
        return min(cands, key=lambda c: c[0])

    def fit_null(self, data):
        return self.fit(data, self.tset.dm[0], s=0.0)

    # ---------------- dm41 profiling
    def _screen_setup(self, data, pars0, lam_w=None):
        """Quadratic approximation of 2NLL in (s, nuisances), expanded at s = 0
        and the nuisances of pars0; weights 1/lam_w (default: s = 0 rate).
        Rates and their nuisance derivatives come from the pyhf model."""
        n, aux = data
        a0, b0 = pars0[IES], pars0[INORM]
        dm0 = self.tset.dm[0]
        lam0 = self.expected([a0, 0.0, b0], dm0)
        f = float(np.mean(lam0 / self.expected([a0, 0.0, 0.0], dm0)))  # norm factor
        h = 1e-4
        Jn = np.stack([(self.expected([a0 + h, 0.0, b0], dm0) - self.expected([a0 - h, 0.0, b0], dm0)) / (2 * h),
                       (self.expected([a0, 0.0, b0 + h], dm0) - self.expected([a0, 0.0, b0 - h], dm0)) / (2 * h)],
                      axis=1)
        w = 1.0 / (lam0 if lam_w is None else lam_w)
        r = n - lam0
        Hnn = 2.0 * (Jn.T * w) @ Jn + 2.0 * np.eye(2)
        gn = -2.0 * (Jn.T @ (w * r)) + 2.0 * (np.array([a0, b0]) - aux)
        Hinv = np.linalg.inv(Hnn)
        return dict(a0=a0, f=f, w=w, r=r, Jn=Jn, gn=gn, Hinv=Hinv,
                    base=0.5 * gn @ Hinv @ gn)

    def _screen(self, st, D):
        """Approximate 2NLL drop from the s = 0 fit, profiled over s and nuisances,
        for deficit templates D (3, ..., nr). Returns (drop, s*)."""
        a = st["a0"]
        shift = a * (D[1] - D[0]) if a >= 0 else a * (D[0] - D[2])  # linear escale shift
        q = -st["f"] * (D[0] + shift)
        wq = q * st["w"]
        gs = -2.0 * wq @ st["r"]
        hss = 2.0 * np.sum(wq * q, axis=-1)
        hsn = 2.0 * wq @ st["Jn"]
        geff = gs - hsn @ st["Hinv"] @ st["gn"]
        heff = hss - np.einsum("...i,ij,...j->...", hsn, st["Hinv"], hsn)
        sstar = np.clip(-geff / heff, 0.0, 1.0)
        drop = -(geff * sstar + 0.5 * heff * sstar ** 2) + st["base"]
        return drop, sstar

    def screen_grid(self, data, pars0):
        st = self._screen_setup(data, pars0)
        return self._screen(st, self.tset.D)

    def global_min(self, data, k=3, null=None, extra=()):
        """min over (s, dm) of 2NLL. `null` = fit_null result if already known,
        `extra` = 2NLL values of other fits on the same data.
        Returns (2NLL, dm_hat, s_hat)."""
        F0, pars0 = null if null is not None else self.fit_null(data)
        best = (F0, np.nan, 0.0, pars0)
        # pass 1 expands at the s = 0 fit; pass 2 at the best fit so far
        for npass in range(2):
            if npass == 1:
                if not best[2] > 0:
                    break
                lam = self.expected(best[3], best[1])
                st = self._screen_setup(data, best[3], lam_w=lam)
            else:
                st = self._screen_setup(data, pars0)
            best = self._search(data, st, k, best)
        for F in extra:
            if F < best[0]:
                best = (F, np.nan, np.nan, None)
        return best[:3]

    def _search(self, data, st, k, best):
        drop, _ = self._screen(st, self.tset.D)
        ldm = self.tset.ldm
        # local maxima of the drop (edges included), largest first
        pad = np.concatenate([[-np.inf], drop, [-np.inf]])
        peaks = np.flatnonzero((drop >= pad[:-2]) & (drop >= pad[2:]) & (drop > 0))
        peaks = peaks[np.argsort(drop[peaks])[::-1][:k]]
        best_peak = None
        for i in peaks:
            lo, hi = ldm[max(i - 1, 0)], ldm[min(i + 1, len(ldm) - 1)]
            res = minimize_scalar(lambda x: -self._screen(st, self.tset.D_at(np.exp(x)))[0],
                                  bounds=(lo, hi), method="bounded",
                                  options={"xatol": 0.02 * self.tset.step})
            dm = float(np.exp(res.x))
            s0 = float(self._screen(st, self.tset.D_at(dm))[1])
            F, pars = self.fit(data, dm, s_inits=(s0, 0.0, 0.3))
            if F < best[0]:
                best, best_peak = (F, dm, pars[IS], pars), i
        if best_peak is not None:
            # the approximation can misplace the minimum when s is large:
            # Brent with Minuit fits over the basin of the best peak
            jl = jr = best_peak
            while jl > 0 and drop[jl - 1] <= drop[jl]:
                jl -= 1
            while jr < len(drop) - 1 and drop[jr + 1] <= drop[jr]:
                jr += 1
            last = [best[3]]

            def full(x):
                F, pars = self.fit(data, float(np.exp(x)), s_inits=(last[0][IS], 0.0, 0.3))
                last[0] = pars
                return F
            res = minimize_scalar(full, bounds=(ldm[jl], ldm[jr]), method="bounded",
                                  options={"xatol": 0.3 * self.tset.step})
            if res.fun < best[0]:
                F, pars = self.fit(data, float(np.exp(res.x)), s_inits=(last[0][IS], 0.0, 0.3))
                best = (F, float(np.exp(res.x)), pars[IS], pars)
        return best

    # ---------------- Asimov scan
    def limit(self, data, dm, F0, c, smin=1e-4):
        """Smallest s with 2NLL(s, dm) - F0 = c (Asimov: 2NLL rises from s = 0)."""
        g = lambda ls: self.fit(data, dm, s=float(np.exp(ls)))[0] - F0 - c  # noqa: E731
        if g(0.0) < 0:
            return np.nan
        return float(np.exp(brentq(g, np.log(smin), 0.0, xtol=1e-4)))

    def adaptive_dm(self, data, dm_start, c, tol, max_points):
        """Refine dm41 points until ln s_lim is linear in ln dm within tol
        between neighbours (or the interval reaches the template spacing)."""
        F0, _ = self.fit_null(data)
        pts = {float(d): self.limit(data, d, F0, c) for d in dm_start}
        todo = list(zip(dm_start[:-1], dm_start[1:]))
        while todo and len(pts) < max_points:
            a, b = todo.pop(0)
            if np.log(b / a) < 4 * self.tset.step:
                continue
            m = float(np.sqrt(a * b))
            pts[m] = self.limit(data, m, F0, c)
            la, lb, lm = (np.log(pts[x]) for x in (a, b, m))
            if not np.all(np.isfinite([la, lb, lm])) or abs(lm - 0.5 * (la + lb)) > tol:
                todo += [(a, m), (m, b)]
        dm = np.array(sorted(pts))
        return dm, np.array([pts[d] for d in dm]), F0

    def grid(self, data, dm, sin14, k=3):
        """2NLL on the (dm, sin14) grid; dchi2 raster and 2D."""
        null = self.fit_null(data)
        nll = np.array([[self.fit(data, d, s=s)[0] if s > 0 else null[0] for s in sin14]
                        for d in dm])
        own = np.array([self.fit(data, d)[0] for d in dm])
        own = np.minimum(own, nll.min(axis=1))
        glob = self.global_min(data, k=k, null=null, extra=own)
        return {"nll": nll, "own": own, "glob": glob[0], "dm_hat": glob[1], "s_hat": glob[2],
                "dchi2_2d": nll - glob[0], "dchi2_raster": nll - own[:, None]}

    # ---------------- FC
    def fc_point(self, data, dm, s0, ntoys, rng, k=3):
        """dchi2_2d and dchi2_raster over toys at (s0, dm); profile
        construction (nuisances at their conditional MLE on `data`)."""
        _, pars_c = self.fit(data, dm, s=s0)
        d2, dr = np.empty(ntoys), np.empty(ntoys)
        for t, x in enumerate(self.sample(pars_c, dm, ntoys, rng)):
            F_fix, _ = self.fit(x, dm, s=s0)
            F_own = min(self.fit(x, dm, s_inits=(s0, 0.0, 0.3))[0], F_fix)
            dr[t] = F_fix - F_own
            d2[t] = F_fix - self.global_min(x, k=k, extra=(F_own,))[0]
        return d2, dr
