"""Binned likelihood of renelim.model with D(dm41) as an input.

Same model and conventions as the pyhf workspace (pyhf 0.8 defaults):
  rate  = f_norm(b) * [ (T0 + h(a; T0)) + s * (-D + h(a; -D)) ]
  2NLL  = -2 [ sum_bins Pois(n | rate) + sum_{a,b} Gaus(aux | par, 1) ]
with h the code4p histosys delta (escale, a) and f_norm the code4 normsys
factor (norm, b). Writing it in jax with the templates as arguments lets
one compiled function serve every dm41, so dm41 can be profiled
continuously. Parameter order: escale, s, norm (as in pyhf).
"""
import jax

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402
import numpy as np  # noqa: E402
from jax.scipy.special import gammaln  # noqa: E402

PAR_NAMES = ("escale", "s", "norm")
IES, IS, INORM = 0, 1, 2
BOUNDS = ((-5.0, 5.0), (0.0, 1.0), (-5.0, 5.0))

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


def code4(b, hi, lo, c, xp=jnp):
    poly = 1.0 + sum(c[i] * b ** (i + 1) for i in range(6))
    return xp.where(b >= 1, hi ** b, xp.where(b > -1, poly, lo ** (-b)))


def code4p(a, nom, up, dn, xp=jnp):
    """Additive histosys delta, pyhf code4p."""
    du, dd = up - nom, nom - dn
    S, A = 0.5 * (du + dd), 0.0625 * (du - dd)
    a2 = a * a
    inner = a * S + a2 * (a2 * (3 * a2 - 10) + 15) * A
    return xp.where(a > 1, a * du, xp.where(a < -1, a * dd, inner))


def expected(p, T0, D, nc):
    """nc = (hi, lo, code4 coefficients) of the norm modifier."""
    a, s, b = p[IES], p[IS], p[INORM]
    reac = T0[0] + code4p(a, T0[0], T0[1], T0[2])
    defi = -D[0] + code4p(a, -D[0], -D[1], -D[2])
    return code4(b, nc[0], nc[1], nc[2]) * (reac + s * defi)


def twice_nll(p, n, aux, T0, D, nc):
    lam = expected(p, T0, D, nc)
    main = jnp.sum(n * jnp.log(lam) - lam - gammaln(n + 1.0))
    nuis = jnp.stack([p[IES], p[INORM]])
    cons = jnp.sum(-0.5 * (aux - nuis) ** 2 - 0.5 * jnp.log(2 * jnp.pi))
    return -2.0 * (main + cons)


f_twice_nll = jax.jit(twice_nll)
g_twice_nll = jax.jit(jax.grad(twice_nll))
f_expected = jax.jit(expected)
# d expected / d (escale, norm) at s = 0 (independent of D there)
j_nuis = jax.jit(jax.jacfwd(lambda q, T0, D, nc: expected(
    jnp.stack([q[0], 0.0, q[1]]), T0, D, nc)))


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
