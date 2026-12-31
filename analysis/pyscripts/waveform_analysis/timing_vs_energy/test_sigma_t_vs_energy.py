"""Tests of sigma_t_vs_energy helpers on synthetic pairs: python3 -m pytest test_sigma_t_vs_energy.py -q"""
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sigma_t_vs_energy as S


def test_make_pairs_counts_order_and_dt():
    cl = np.array([0, 0, 0, 1, 1, 2, 3, 3, 3, 3])
    mod = np.array([7, 3, 5, 9, 2, 4, 1, 8, 6, 2])
    t = mod * 0.1 + cl                       # t depends on module only within a cluster
    e = np.arange(10.0) + 20
    p = S.make_pairs(cl, mod, t, e)
    assert p["e1"].size == 3 + 1 + 0 + 6
    assert np.all(p["m1"] < p["m2"])
    assert np.allclose(p["dt"], (p["m1"] - p["m2"]) * 0.1)
    assert set(np.unique(p["cl"])) == {0, 1, 3}


def test_gauss_const_recovers_sigma_t_with_flat_background():
    rng = np.random.default_rng(3)
    st = 0.200                                                     # ns per hit
    dt = rng.normal(0, st, 40000) - rng.normal(0, st, 40000)
    dt = np.concatenate([dt, rng.uniform(-3, 3, 4000)])            # flat accidentals
    f = S.fit_gauss_const(dt)
    assert abs(f["sig"] / np.sqrt(2) - st) < 3 * f["esig"] / np.sqrt(2) + 0.002
    assert f["k"] > 0 and f["chi2"] / f["ndf"] < 2.0


def test_merge_bins_minimum_and_width():
    rng = np.random.default_rng(4)
    e = np.exp(rng.uniform(np.log(10), np.log(1000), 200000))
    w = rng.random(e.size) < (10 / e) ** 1.5                       # steeply falling spectrum
    e1 = e[w]
    e2 = e1 * np.exp(rng.normal(0, 0.1, e1.size))
    edges = S.fine_edges(1000.0)
    kept, dropped = S.merge_bins(e1, e2, edges, nmin=500, rmax=2.0)
    assert kept
    for lo, hi, n in kept:
        assert n >= 500 and hi / lo <= 2.0 + 1e-9
        assert n == int(S.in_bin(e1, e2, lo, hi).sum())
    for lo, hi, n in dropped:
        assert n < 500
    los = [b[0] for b in kept + dropped]
    assert los == sorted(los) and abs(min(los) - 10.0) < 1e-9     # bins tile the grid from E_MIN


def test_single_axis_merge():
    e = np.r_[np.full(600, 15.0), np.full(300, 50.0), np.full(300, 60.0)]
    kept, dropped = S.merge_bins(e, e, S.fine_edges(100.0), nmin=500, rmax=2.0)
    assert (kept[0][2], kept[1][2]) == (600, 600)
    assert kept[1][0] <= 50 < 60 < kept[1][1]


def test_power_fit_recovers_eq11():
    e = np.geomspace(20, 1500, 25)
    s = S.nps_eq11(e)
    es = 0.02 * s
    rng = np.random.default_rng(5)
    f = S.fit_power(e, s * (1 + rng.normal(0, 0.02, e.size)), es)
    assert abs(f["a"] - S.NPS_A) < 3 * f["ea"] and abs(f["p"] - S.NPS_P) < 3 * f["ep"]
    assert f["n"] == int(((e >= 50) & (e <= 700)).sum())
    g = S.fit_power(e, s, es, p_fixed=S.NPS_P)
    assert abs(g["a"] - S.NPS_A) < 1e-6 and g["chi2"] < 1e-8


def test_quad_fit_recovers_terms_and_flags_bounds():
    e = np.geomspace(10, 2000, 30)
    a, b, c = 0.010, 0.080, 0.060
    s = S.quad_model(e / 1000, a, b, c)
    f = S.fit_quad(e, s, 0.01 * s)
    assert abs(f["a"] - a) < 1e-4 and abs(f["b"] - b) < 1e-4 and abs(f["c"] - c) < 1e-4
    v, ev = S.quad_err(np.array([100.0, 1000.0]), f)
    assert np.allclose(v, S.quad_model(np.array([0.1, 1.0]), a, b, c), rtol=1e-4) and np.all(ev > 0)
    g = S.fit_quad(e, S.quad_model(e / 1000, 0.0, b, c), 0.01 * s)   # no 1/E term: a must sit at its bound
    assert "a" in g["at_bound"] and np.isnan(g["ea"])


def test_end_to_end_synthetic_clusters():
    """Members with sigma_t(E) = Eq. (11): pairs, same-bin selection, fit; sigma_t per bin within 5 % of Eq. (11) at the bin's E."""
    rng = np.random.default_rng(6)
    ncl, nm = 30000, 6
    cl = np.repeat(np.arange(ncl), nm)
    mod = np.tile(np.arange(nm), ncl)
    e = np.exp(rng.uniform(np.log(40), np.log(400), cl.size))
    t = rng.normal(0, S.nps_eq11(e)) + 0.05 * mod               # per-module offsets cancel within a fixed module pair only
    p = S.make_pairs(cl, mod, t - 0.05 * mod, e)
    kept, _ = S.merge_bins(p["e1"], p["e2"], S.fine_edges(400.0, 40.0, 5), nmin=2000, rmax=2.0)
    assert len(kept) >= 3
    for lo, hi, n in kept:
        m = S.in_bin(p["e1"], p["e2"], lo, hi)
        f = S.fit_gauss_const(p["dt"][m])
        # sigma_dt^2 = s(E1)^2 + s(E2)^2, averaged over the bin
        expect = np.sqrt(np.mean(S.nps_eq11(p["e1"][m]) ** 2 + S.nps_eq11(p["e2"][m]) ** 2) / 2)
        assert abs(f["sig"] / np.sqrt(2) / expect - 1) < 0.05


def test_interp_loglog():
    v = S.interp_loglog(100.0, [50, 200], [0.4, 0.1], [0.01, 0.03])
    assert abs(v[0] - 0.2) < 1e-12 and abs(v[1] - 0.02) < 1e-12
    assert S.interp_loglog(10.0, [50, 200], [0.4, 0.1], [0.01, 0.01]) is None
