import numpy as np
import pytest
from scipy.integrate import quad

from renelim.config import load_config, make_edges
from renelim.physics import K_OSC, osc_bin_integrals
from renelim.response import gaussian_response
from renelim.templates import CoreSpectra, build_templates


@pytest.fixture(scope="module")
def cfg():
    return load_config("config.yaml")


@pytest.fixture(scope="module")
def tpl(cfg):
    small = dict(cfg, templates={"dm41": dict(cfg["templates"]["dm41"], n=41)})
    return build_templates(small)


@pytest.mark.parametrize("k", [0.0, 0.5, 5.0, 60.0, 300.0, 3000.0, 2.0e4])
def test_osc_bin_integral_matches_quad(k):
    edges = np.array([2.0, 2.025, 3.0, 3.1, 7.975, 8.0])
    g = np.array([1.0, 0.9, 0.5, 0.45, 0.02, 0.019])
    got = osc_bin_integrals(edges, g, [k])[0]
    for i in range(len(edges) - 1):
        e0, e1 = edges[i], edges[i + 1]
        b = (g[i + 1] - g[i]) / (e1 - e0)
        a = g[i] - b * e0
        ref, _ = quad(lambda e: (a + b * e) * np.sin(k / e) ** 2, e0, e1,
                      limit=20000, epsabs=1e-13, epsrel=1e-11)
        assert got[i] == pytest.approx(ref, rel=1e-7, abs=1e-12)


@pytest.mark.parametrize("dm2", [0.1, 1.0, 10.0])
def test_linear_envelope_is_accurate(cfg, dm2):
    """Linear-in-bin envelope vs exact log-interpolated envelope, near core."""
    from renelim.templates import envelope
    edges = make_edges(cfg["binning"]["true_energy"])
    r = cfg["reactors"][0]
    c = CoreSpectra(cfg, r, edges, seed=1)
    L = np.sum(c.L * c.wL)
    k = K_OSC * dm2 * L
    got = osc_bin_integrals(edges, c.g_edges, [k])[0]
    sel = slice(0, len(got), 17)
    for i in range(len(got))[sel]:
        e0, e1 = edges[i], edges[i + 1]
        f = lambda e: envelope(cfg, r["fractions"], np.array([e]))[0] * np.sin(k / e) ** 2
        ref, _ = quad(f, e0, e1, limit=2000, epsrel=1e-10)
        assert got[i] == pytest.approx(ref, rel=2e-3)


def test_response_columns(cfg):
    b = cfg["binning"]
    te, re = make_edges(b["true_energy"]), make_edges(b["prompt_energy"])
    R = gaussian_response(te, re, cfg["detector"]["resolution"])
    assert np.all(R >= 0)
    col = R.sum(axis=0)
    assert np.all(col <= 1 + 1e-12)
    ec = 0.5 * (te[:-1] + te[1:]) - 0.782
    inside = (ec > re[0] + 1.0) & (ec < re[-1] - 1.0)  # > 6 sigma from window edges
    assert np.allclose(col[inside], 1.0, atol=1e-6)


def test_full_oscillation_positive(tpl):
    assert np.all(tpl["T0"][0] - tpl["D"][0] > 0)


def test_high_dm_averages_to_half(tpl):
    frac = tpl["D"][0, -1].sum() / tpl["T0"][0].sum()
    assert frac == pytest.approx(0.5, abs=0.01)


@pytest.mark.parametrize("idm", [0, 20, 40])
def test_likelihood_matches_pyhf(tpl, idm):
    """2NLL and expected rates equal the pyhf model, inside and outside
    |alpha| < 1 (code4 / code4p polynomial and extrapolation regions)."""
    from renelim import likelihood as lk
    from renelim.model import make_model
    D = tpl["D"][:, idm]
    m = make_model(tpl["T0"], D, 0.05)
    assert tuple(m.config.par_order) == lk.PAR_NAMES
    nc = (1.05, 0.95, lk.code4_coeffs(1.05, 0.95))
    rng = np.random.default_rng(idm)
    for p in ([0.0, 0.0, 0.0], [0.3, 0.1, -0.4], [1.7, 0.5, -2.2], [-1.3, 1.0, 1.4]):
        p = np.array(p)
        assert np.allclose(lk.expected(p, tpl["T0"], D, nc), m.expected_actualdata(p), rtol=1e-12)
        n = rng.poisson(m.expected_actualdata(p)).astype(float)
        aux = rng.normal(size=2)
        ref = -2 * float(m.logpdf(p, np.concatenate([n, aux]))[0])
        assert lk.twice_nll(p, n, aux, tpl["T0"], D, nc) == pytest.approx(ref, rel=1e-12)


@pytest.mark.parametrize("p", [[0.3, 0.1, -0.4], [1.7, 0.5, -2.2], [-1.3, 0.9, 1.4], [0.0, 0.0, 0.0]])
def test_likelihood_gradient(tpl, p):
    """Analytic gradient against central differences."""
    from renelim import likelihood as lk
    D = tpl["D"][:, 20]
    nc = (1.05, 0.95, lk.code4_coeffs(1.05, 0.95))
    n = np.random.default_rng(2).poisson(tpl["T0"][0]).astype(float)
    aux = np.array([0.3, -0.5])
    p = np.array(p)
    _, g = lk.twice_nll_grad(p, n, aux, tpl["T0"], D, nc)
    h = 1e-6
    num = [(lk.twice_nll(p + h * e, n, aux, tpl["T0"], D, nc)
            - lk.twice_nll(p - h * e, n, aux, tpl["T0"], D, nc)) / (2 * h) for e in np.eye(3)]
    assert np.allclose(g, num, rtol=1e-5, atol=1e-4)


def test_template_interpolation_hits_grid(tpl):
    from renelim.likelihood import TemplateSet
    ts = TemplateSet(tpl)
    for i in (0, 7, 40):
        assert np.allclose(ts.D_at(ts.dm[i]), tpl["D"][:, i], rtol=1e-10)


def test_global_min_not_above_grid_fits(tpl):
    """dm41-profiled minimum is at least as low as Minuit fits on the grid."""
    from renelim.stats import Analysis
    A = Analysis(tpl, 0.05)
    rng = np.random.default_rng(1)
    for s0, dm in ((0.0, 1.0), (0.03, 1.0), (0.3, 0.2)):
        x = A.sample(np.array([0.0, s0, 0.0]), dm, 1, rng)[0]
        F = min(A.fit(x, d)[0] for d in A.tset.dm)
        assert A.global_min(x)[0] <= F + 1e-3
