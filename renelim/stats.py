"""Fits, dm41 profiling, Asimov scan, FC toys and pseudo-experiments.

Test statistic at (s0, dm) for data x:
  dchi2_2d(s0, dm)     = 2NLL(x | s0, dm) - min over (s, dm') of 2NLL(x | s, dm')
  dchi2_raster(s0, dm) = 2NLL(x | s0, dm) - min over s of 2NLL(x | s, dm)
nuisances always profiled, s in [0, 1], dm' over the template range.

The minimum over dm' is found in three steps:
  1. at the s = 0 fit, a quadratic (Gauss-Newton) approximation of 2NLL,
     profiled over s and nuisances, is evaluated on the whole template grid;
  2. its lowest `k` local minima are refined in log dm (Brent, same
     approximation, templates interpolated);
  3. Minuit fits at the refined points; the minimum of these, the s = 0 fit
     and any other fit done on the same data is taken.
scripts/check_globalmin.py compares this with brute-force Minuit fits.
"""
import numpy as np
from iminuit import Minuit
from scipy.optimize import brentq, minimize_scalar

from . import likelihood as lk

S_INITS = (0.0, 0.03, 0.3)


class Analysis:
    def __init__(self, tpl, norm, tol=0.01):
        self.tset = lk.TemplateSet(tpl)
        self.T0 = self.tset.T0
        self.nc = (1.0 + norm, 1.0 - norm, lk.code4_coeffs(1.0 + norm, 1.0 - norm))
        self.tol = tol
        self.nfail = 0
        self.nfit = 0

    # ---------------- model
    def expected(self, pars, dm):
        return lk.expected(np.asarray(pars, float), self.T0, self.tset.D_at(dm), self.nc)

    def asimov(self, s=0.0, dm=1.0):
        pars = np.array([0.0, s, 0.0])
        return self.expected(pars, dm), np.zeros(2)

    def sample(self, pars, dm, ntoys, rng):
        """Toys (main, aux): Poisson main data, aux ~ N(nuisance, 1)."""
        lam = self.expected(pars, dm)
        n = rng.poisson(lam, size=(ntoys, lam.size)).astype(float)
        aux = rng.normal(np.array([pars[lk.IES], pars[lk.INORM]]), 1.0, size=(ntoys, 2))
        return list(zip(n, aux))

    # ---------------- Minuit fits
    def _migrad(self, data, D, x0, fix_s, strategy):
        n, aux = data
        cache = {}

        def eval_(x):
            key = tuple(x)
            if key not in cache:
                cache.clear()
                cache[key] = lk.twice_nll_grad(np.asarray(x, float), n, aux, self.T0, D, self.nc)
            return cache[key]
        f = lambda x: eval_(x)[0]  # noqa: E731
        g = lambda x: eval_(x)[1]  # noqa: E731
        m = Minuit(f, np.asarray(x0, float), grad=g, name=lk.PAR_NAMES)
        m.errordef = Minuit.LEAST_SQUARES
        m.limits = lk.BOUNDS
        m.tol = self.tol
        m.strategy = strategy
        m.fixed["s"] = fix_s
        m.migrad()
        self.nfit += 1
        return m.valid, m.fval, np.array(m.values)

    def fit(self, data, dm, s=None, s_inits=S_INITS):
        """(2NLL, pars) at fixed dm; s fixed if given, else free in [0, 1]."""
        D = self.tset.D_at(dm)
        inits = (s,) if s is not None else s_inits
        cands = []
        for strategy in (0, 1):
            for si in inits:
                ok, fval, pars = self._migrad(data, D, [0.0, si, 0.0], s is not None, strategy)
                if ok:
                    return fval, pars
                cands.append((fval, pars))
        self.nfail += 1
        return min(cands, key=lambda c: c[0])

    def fit_null(self, data):
        return self.fit(data, self.tset.dm[0], s=0.0)

    # ---------------- dm41 profiling
    def _screen_setup(self, data, pars0, lam_w=None):
        """Quadratic approximation of 2NLL in (s, nuisances), expanded at s = 0
        and the nuisances of pars0; weights 1/lam_w (default: s = 0 rate)."""
        n, aux = data
        a0, b0 = pars0[lk.IES], pars0[lk.INORM]
        lam0 = self.expected([a0, 0.0, b0], self.tset.dm[0])
        Jn = lk.jac_nuis_s0((a0, b0), self.T0, self.nc)  # (nr, 2)
        w = 1.0 / (lam0 if lam_w is None else lam_w)
        r = n - lam0
        f = lk.code4(b0, *self.nc)[0]
        Hnn = 2.0 * (Jn.T * w) @ Jn + 2.0 * np.eye(2)
        gn = -2.0 * (Jn.T @ (w * r)) + 2.0 * (np.array([a0, b0]) - aux)
        Hinv = np.linalg.inv(Hnn)
        return dict(a0=a0, f=f, w=w, r=r, Jn=Jn, gn=gn, Hinv=Hinv,
                    base=0.5 * gn @ Hinv @ gn)

    def _screen(self, st, D):
        """Approximate 2NLL drop from the s = 0 fit, profiled over s and nuisances,
        for deficit templates D (3, ..., nr). Returns (drop, s*)."""
        q = st["f"] * (-D[0] + lk.code4p(st["a0"], -D[0], -D[1], -D[2])[0])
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
                best, best_peak = (F, dm, pars[lk.IS], pars), i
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
                F, pars = self.fit(data, float(np.exp(x)), s_inits=(last[0][lk.IS], 0.0, 0.3))
                last[0] = pars
                return F
            res = minimize_scalar(full, bounds=(ldm[jl], ldm[jr]), method="bounded",
                                  options={"xatol": 0.3 * self.tset.step})
            if res.fun < best[0]:
                F, pars = self.fit(data, float(np.exp(res.x)), s_inits=(last[0][lk.IS], 0.0, 0.3))
                best = (F, float(np.exp(res.x)), pars[lk.IS], pars)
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
