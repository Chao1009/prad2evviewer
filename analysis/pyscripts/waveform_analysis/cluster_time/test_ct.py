"""Tests of the cluster_time helpers (synthetic data only): python3 -m pytest test_ct.py -q"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ct_common as K


def test_core_sigma_recovered():
    rng = np.random.default_rng(1)
    x = np.concatenate([rng.normal(0.1, 0.100, 200000), rng.normal(0.1, 0.5, 4000)])   # Gaussian core plus 2 % wide tail
    mu, s, es, n = K.gauss_core(x)
    assert abs(s - 0.100) / 0.100 < 0.03
    assert abs(mu - 0.1) < 0.002
    r = K.summarize(x)
    assert 0.08 < r["sig_fwhm"] < 0.115 and r["tail3"] > 0.005


def test_recentre_wrapped_peak_at_half_period():
    P = K.P_MEAS
    rng = np.random.default_rng(2)
    phi = K.C.fold(P / 2 + rng.normal(0, 0.08, 50000), P)          # peak sits on the wrap, values at both +-P/2
    assert phi.max() > 0.9 * P / 2 and phi.min() < -0.9 * P / 2
    r = K.recentre_wrapped(phi)
    assert abs(r.mean()) < 0.005
    assert abs(r.std() - 0.08) / 0.08 < 0.03
    phi2 = K.C.fold(-P / 2 + rng.normal(0, 0.08, 50000), P)
    assert abs(K.recentre_wrapped(phi2).std() - 0.08) / 0.08 < 0.03


def test_amp_fit_recovers_a_b():
    a, b = 30.0, 0.060            # ns ADC, ns
    A = np.geomspace(100, 3000, 10)
    err = 0.02 * K.amp_model(A, a, b)
    rng = np.random.default_rng(3)
    s = K.amp_model(A, a, b) + rng.normal(0, err)
    f = K.fit_amp(A, s, err)
    assert abs(f["a"] - a) / a < 0.05 and abs(f["b"] - b) / b < 0.05


def test_select_ep_rejects_moller_pair_accepts_elastic():
    rt = "2.24 GeV H2"
    c = K.EP_CFG[rt]
    pitch = 20.77                                         # synthetic 34 x 34 PbWO4 grid (rows 15-20 x cols 15-20 are the excluded centre block)
    ij = np.array([(i, j) for i in range(34) for j in range(34)])
    mx, my = (ij[:, 1] - 16.5) * pitch, (ij[:, 0] - 16.5) * pitch
    pw = np.ones(len(ij), bool)
    seed = int(np.flatnonzero((np.abs(mx - 4.5 * pitch) < 1) & (np.abs(my - 0.5 * pitch) < 1))[0])      # col 22, row 18: radius 94 mm, outside the centre block
    th = K.theta_deg(mx[seed], my[seed], c["hz"])
    ep = float(K.e_elastic(th, c["ebeam"], K.MASS[c["target"]]))
    ee = float(K.e_moller(th, c["ebeam"]))
    assert ep > 2000 and ee < 0.8 * ep                    # elastic and Moller electron are well apart at this angle
    seed_e = np.array([0.7 * ep, 0.7 * ep, 0.7 * ee, 0.7 * ee])
    e = np.array([ep, ep, ee, ee])
    x, y = np.full(4, mx[seed]), np.full(4, my[seed])
    n_big = np.array([1, 2, 1, 2])                        # elastic; elastic with a second cluster; single Moller-like cluster; Moller pair member
    flow = {}
    m = K.select_ep(rt, e, x, y, np.full(4, seed), seed_e, n_big, np.ones(4, bool), mx, my, pw, flow)
    assert m.tolist() == [True, False, False, False]
    assert K.moller_tag(e, x, y, rt).tolist() == [False, False, True, True]
    assert flow["input"] == 4 and flow["single"] == 2 and flow["not_moller"] == 1
    # a seed in the excluded centre block and an off-window energy are rejected
    cen = int(np.flatnonzero((np.abs(mx - 0.5 * pitch) < 1) & (np.abs(my - 0.5 * pitch) < 1))[0])
    assert not K.select_ep(rt, e[:1], x[:1], y[:1], [cen], seed_e[:1], [1], [True], mx, my, pw)[0]
    assert not K.select_ep(rt, 0.8 * e[:1], x[:1], y[:1], [seed], seed_e[:1], [1], [True], mx, my, pw)[0]


def test_split_step_recovered():
    """Two splits of one run, split 20 shifted by P/2 (run-level recentre keeps the step); no board flag on uniform modules."""
    import ct_split_dtrf as S
    P = K.P_MEAS
    rng = np.random.default_rng(5)
    n, mods = 6000, 4
    off = np.array([0.1, -0.4, 0.7, 1.2])                       # module offsets (ns)
    seed = rng.integers(0, mods, 2 * n)
    split = np.repeat([10, 20], n)
    step = np.where(split == 20, P / 2, 0.0)
    phi = K.C.fold(off[seed] + step + rng.normal(0, 0.08, 2 * n), P)
    # weight the run so the run-level circular mean is defined: 70 % of the clusters in split 10
    keep = np.concatenate([np.arange(n), n + np.arange(int(0.43 * n))])
    rows, _ = S.per_split(phi[keep], seed[keep], split[keep], P, nmod=50)
    assert [w["split"] for w in rows] == [10, 20]
    d = K.C.fold(rows[1]["mu_rc"] - rows[0]["mu_rc"], P)
    assert abs(abs(d) - P / 2) < 0.1 and abs(rows[0]["sig_core"] - 0.08) < 0.01


def _split_phi(rng, n, weights=(1.0,), centres=(0.0,), sig=0.12):
    P = K.P_MEAS
    st = rng.choice(len(weights), n, p=weights)
    return K.C.fold(np.asarray(centres)[st] + rng.normal(0, sig, n), P), st


def test_rf_flag_single_state_ok():
    import rf_frame_flag as F
    x, _ = _split_phi(np.random.default_rng(10), 20000)
    v = F.classify(x)
    assert v["flag"] == "ok" and v["k"] == 1 and (v["state"] == -1).all()


def test_rf_flag_two_states_at_p_over_3():
    import rf_frame_flag as F
    P = K.P_MEAS
    rng = np.random.default_rng(11)
    x, st = _split_phi(rng, 20000, (0.55, 0.45), (-P / 6, P / 6))      # lower state 55 %
    v = F.classify(x)
    assert v["flag"] == "multistate" and v["k"] == 2
    assert abs(v["separation_ns"] - P / 3) < 0.05
    assert abs(v["weights"][0] - 0.55) < 0.05 and abs(v["weights"][1] - 0.45) < 0.05
    assert (v["state"] == st).mean() >= 0.98
    assert abs(v["state_means"][1] - v["state_means"][0] - P / 3) < 0.05


def test_rf_flag_too_few_clusters_insufficient():
    import rf_frame_flag as F
    P = K.P_MEAS
    x, _ = _split_phi(np.random.default_rng(12), F.N_MIN - 1, (0.5, 0.5), (-P / 6, P / 6))
    assert F.classify(x)["flag"] == "insufficient"
