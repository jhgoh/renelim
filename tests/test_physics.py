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
    return build_templates(cfg)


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


def test_pyhf_expected_matches_templates(tpl):
    from renelim.model import make_models
    models = make_models(tpl, 0.05)
    for idm in (0, len(models) // 2, len(models) - 1):
        m = models[idm]
        for s in (0.0, 0.1, 1.0):
            pars = m.config.suggested_init()
            pars[m.config.poi_index] = s
            exp = m.expected_actualdata(pars)
            ref = tpl["T0"][0] - s * tpl["D"][0, idm]
            assert np.allclose(exp, ref, rtol=1e-10)
