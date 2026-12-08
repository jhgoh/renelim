"""Binned likelihood of renelim.model with D(dm41) as an input.

Same model and conventions as the pyhf workspace (pyhf 0.8 defaults):
  rate  = f_norm(b) * [ (T0 + h(a; T0)) + s * (-D + h(a; -D)) ]
  2NLL  = -2 [ sum_bins Pois(n | rate) + sum_{a,b} Gaus(aux | par, 1) ]
with h the code4p histosys delta (escale, a) and f_norm the code4 normsys
factor (norm, b). Taking the templates as arguments lets one function serve
every dm41, so dm41 can be profiled continuously; tests check it against the
pyhf model. Gradients are analytic. Parameter order: escale, s, norm (as in pyhf).
"""
import numpy as np
from scipy.special import gammaln

PAR_NAMES = ("escale", "s", "norm")
IES, IS, INORM = 0, 1, 2
BOUNDS = ((-5.0, 5.0), (0.0, 1.0), (-5.0, 5.0))
LOG_2PI = np.log(2.0 * np.pi)

_A_INV = np.array([
    [15 / 16, -15 / 16, -7 / 16, -7 / 16, 1 / 16, -1 / 16],
    [3 / 2, 3 / 2, -9 / 16, 9 / 16, 1 / 16, 1 / 16],
    [-5 / 8, 5 / 8, 5 / 8, 5 / 8, -1 / 8, 1 / 8],
    [-3 / 2, -3 / 2, 7 / 8, -7 / 8, -1 / 8, -1 / 8],
    [3 / 16, -3 / 16, -3 / 16, -3 / 16, 1 / 16, -1 / 16],
    [1 / 2, 1 / 2, -5 / 16, 5 / 16, 1 / 16, 1 / 16],
])


def code4_coeffs(hi, lo):
    """Polynomial coefficients of pyhf code4 (alpha0 = 1)."""
    b = np.array([hi - 1, lo - 1, np.log(hi) * hi, -np.log(lo) * lo,
                  np.log(hi) ** 2 * hi, np.log(lo) ** 2 * lo])
    return _A_INV @ b


def code4(b, hi, lo, c):
    """normsys factor and its derivative in b (pyhf code4)."""
    if b >= 1:
        f = hi ** b
        return f, f * np.log(hi)
    if b > -1:
        f = 1.0 + sum(c[i] * b ** (i + 1) for i in range(6))
        return f, sum((i + 1) * c[i] * b ** i for i in range(6))
    f = lo ** (-b)
    return f, -f * np.log(lo)


def code4p(a, nom, up, dn):
    """Additive histosys delta and its derivative in a (pyhf code4p)."""
    du, dd = up - nom, nom - dn
    if a > 1:
        return a * du, du
    if a < -1:
        return a * dd, dd
    S, A = 0.5 * (du + dd), 0.0625 * (du - dd)
    a2 = a * a
    return (a * S + a2 * (a2 * (3 * a2 - 10) + 15) * A,
            S + a * (a2 * (18 * a2 - 40) + 30) * A)


def _parts(p, T0, D, nc):
    a, s, b = p[IES], p[IS], p[INORM]
    hr, dhr = code4p(a, T0[0], T0[1], T0[2])
    hd, dhd = code4p(a, -D[0], -D[1], -D[2])
    f, df = code4(b, *nc)
    reac, defi = T0[0] + hr, -D[0] + hd
    return f, df, reac, defi, dhr, dhd, s


def expected(p, T0, D, nc):
    """Expected main-channel rates; nc = (hi, lo, code4 coefficients) of norm."""
    f, _, reac, defi, _, _, s = _parts(p, T0, D, nc)
    return f * (reac + s * defi)


def twice_nll_grad(p, n, aux, T0, D, nc):
    """2NLL (pyhf -2 logpdf, constants included) and its gradient."""
    f, df, reac, defi, dhr, dhd, s = _parts(p, T0, D, nc)
    base = reac + s * defi
    lam = f * base
    nuis = np.array([p[IES], p[INORM]])
    main = np.sum(n * np.log(lam) - lam - gammaln(n + 1.0))
    cons = np.sum(-0.5 * (aux - nuis) ** 2) - LOG_2PI
    r = 2.0 * (1.0 - n / lam)
    grad = np.array([
        np.sum(r * f * (dhr + s * dhd)) + 2.0 * (nuis[0] - aux[0]),
        np.sum(r * f * defi),
        np.sum(r * df * base) + 2.0 * (nuis[1] - aux[1]),
    ])
    return -2.0 * (main + cons), grad


def twice_nll(p, n, aux, T0, D, nc):
    return twice_nll_grad(p, n, aux, T0, D, nc)[0]


def jac_nuis_s0(q, T0, nc):
    """d expected / d (escale, norm) at s = 0, shape (nreco, 2)."""
    a, b = q
    hr, dhr = code4p(a, T0[0], T0[1], T0[2])
    f, df = code4(b, *nc)
    return np.stack([f * dhr, df * (T0[0] + hr)], axis=1)


class TemplateSet:
    """T0 and D on a log-uniform dm41 grid; D linear in log dm in between."""

    def __init__(self, tpl):
        self.T0 = np.asarray(tpl["T0"], dtype=float)
        self.dm = np.asarray(tpl["dm41"], dtype=float)
        self.D = np.asarray(tpl["D"], dtype=float)  # (3, ndm, nreco)
        self.ldm = np.log(self.dm)
        step = np.diff(self.ldm)
        assert np.allclose(step, step[0], rtol=1e-6), "dm41 grid must be log-uniform"
        self.step = step[0]

    @property
    def dm_range(self):
        return self.dm[0], self.dm[-1]

    def D_at(self, dm):
        """D at one or more dm41 values: (3, nreco) or (3, len(dm), nreco)."""
        x = (np.log(dm) - self.ldm[0]) / self.step
        i = np.clip(np.floor(x).astype(int), 0, len(self.dm) - 2)
        w = np.clip(x - i, 0.0, 1.0)
        return (1 - w)[..., None] * self.D[:, i] + w[..., None] * self.D[:, i + 1]
