#!/usr/bin/env python3
"""test_ts.py -- synthetic tests of the timing_states study (S0 now; S1-S6 tests join per slice).

Run: python3 -m pytest TS/test_ts.py -k s0   (TS = waveform_analysis/timing_states)
"""
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pytest

import ts_common as C
import ts_s0_rf_period as S0

P_TRUE = 4.0077
SPACING = 32 * P_TRUE


def fake_rf(n_ev=4000, n_edge=6, jitter=0.020, seed=1, with_b=True):
    """RF dump dict: per event n_edge A edges (and B edges 1.3 ns earlier) on a 32 x P_TRUE comb, random event phase."""
    rng = np.random.default_rng(seed)
    t0 = rng.uniform(48.0, 48.0 + SPACING, n_ev)
    base = t0[:, None] + SPACING * np.arange(n_edge)[None, :]
    a = base + rng.normal(0, jitter, base.shape)
    b = base - 1.3 + rng.normal(0, jitter, base.shape)
    t = np.concatenate([a, b], axis=1) if with_b else a
    ch = np.concatenate([np.zeros(n_edge), np.full(n_edge, 8)]) if with_b else np.zeros(n_edge)
    k = t.shape[1]
    return dict(ev_num=np.arange(n_ev) + 1000, rf_off=np.arange(n_ev + 1) * k, rf_t=t.ravel().astype(np.float32),
                rf_ch=np.tile(ch, n_ev).astype(np.int8))


def test_s0_period_synth():
    rf = fake_rf()
    pa, pb = C.period(rf, 0), C.period(rf, 8)
    assert abs(pa["P"] - P_TRUE) < 2e-4
    assert abs(pb["P"] - P_TRUE) < 2e-4
    assert pa["n_gap"] == 0 and pa["n_short"] == 0


def test_s0_nearest_next():
    ev_a = np.array([0, 0, 0, 1])
    ta = np.array([100.0, 228.0, 356.0, 100.0])
    t = np.array([110.0, 200.0, 360.0, 150.0, 110.0])
    evk = np.array([0, 0, 0, 1, 2])
    near, nxt, miss = C.nearest_next(t, evk, ev_a, ta)
    assert near[0] == 100.0 and nxt[0] == 228.0          # closer is the earlier edge, next is the later
    assert near[1] == 228.0 and nxt[1] == 228.0          # closer is the later edge
    assert near[2] == 356.0 and np.isnan(nxt[2])         # after the last edge: next NaN, counted missing
    assert miss[2] and not miss[0] and not miss[1]
    assert np.isnan(near[4]) and np.isnan(nxt[4]) and miss[4]   # event without A edges
    # a gap (edge missing between neighbours) is counted
    near, nxt, miss = C.nearest_next(np.array([300.0]), np.array([0]), np.array([0, 0]), np.array([100.0, 356.0]))
    assert miss[0]


def test_s0_delta_zero():
    rng = np.random.default_rng(2)
    n = 5000
    ev_a = np.zeros(8, int)
    ta = 50.0 + SPACING * np.arange(8)
    t = rng.uniform(ta[0] + 1, ta[-1] - 1, n)
    near, nxt, _ = C.nearest_next(t, np.zeros(n, int), ev_a, ta)
    # events whose nearest edge is the previous one are the informative ones
    nn = nxt != near
    assert nn.sum() > 1000
    d = C.delta_next(t, near, nxt, P_TRUE)
    assert np.abs(d).max() < 1e-3                         # 1 ps
    d = C.delta_next(t, near, nxt, 4.1077)
    # plan states +0.91 ns: with delta = fold(t - t_next) - fold(t - t_near) and t_next = t_near + S the sign is minus
    assert np.allclose(d[nn], C.fold(-SPACING, 4.1077)) and abs(abs(d[nn][0]) - 0.9077) < 1e-3
    assert np.allclose(d[~nn], 0.0)


def test_s0_walk_synth():
    rng = np.random.default_rng(3)
    n = 400000
    k = rng.integers(-16, 17, n)                          # RF periods between the nearest edge and the hit
    phi0 = rng.normal(0.3, 0.7, n)
    d = k * P_TRUE + phi0
    # hits at position t relative to a nearest edge: t - t_near = d
    out = {}
    for lab, P in (("fix", 4.008), ("meas", P_TRUE)):
        phi = C.fold(d, P)
        ang = 2 * np.pi * phi / P
        st = S0._bin_stats(d, S0.WD_EDGES, ang, P)
        out[lab] = S0.slope_fit(st, S0.WD_EDGES, P)
    sl_fix, e_fix = out["fix"]
    expect = (P_TRUE - 4.008) / 4.008 * 1e3               # ps/ns
    assert abs(sl_fix - expect) < 0.15 * abs(expect) + 3 * e_fix
    assert abs(sl_fix * 720.0) == pytest.approx(52.0, abs=8.0)   # drift of 50 ps over 720 ns (binned x of discrete k biases it by a few %)
    assert abs(out["meas"][0] * 720.0) < 5.0              # flat within 5 ps


def test_s0_circ_mean():
    rng = np.random.default_rng(4)
    P = 4.008
    phi = C.fold(rng.normal(1.9, 0.3, 20000), P)         # straddles +-2.004
    assert (phi < 0).mean() > 0.1
    assert abs(C.circ_mean(phi, P) - 1.9) < 0.02


# ------------------------------------------------------------------------------------------------------------ S1
import ts_s1_cluster_rf_states as S1


def _members(rows):
    """flat member arrays of one cluster from (module, t, e, k, a) rows; the first row is the seed."""
    m, t, e, k, a = (np.array(c, float) for c in zip(*rows))
    n = len(m)
    return dict(cl=np.zeros(n, int), is_seed=np.arange(n) == 0, t=t, tc=t.copy(), e=e, k=k.astype(int), a=a,
                found=np.ones(n, bool), n_cl=1)


def _times(rows):
    q = _members(rows)
    return C.cluster_times(q["cl"], q["is_seed"], q["t"], q["tc"], q["e"], q["k"], q["a"], q["found"], q["n_cl"])


def test_s1_defs():
    # seed (t 100, E 500) and members (t 102, E 100), (t 104, E 100, h_k 2): the pile-up member is excluded
    o = _times([(0, 100, 500, 1, 900), (1, 102, 100, 1, 300), (2, 104, 100, 2, 300)])
    assert o["t_seed"][0] == 100.0 and o["t_mean"][0] == pytest.approx(101.0)
    assert o["t_ew"][0] == pytest.approx((500 * 100 + 100 * 102) / 600) and abs(o["t_ew"][0] - 100.33) < 0.01
    assert int(o["n_members"][0]) == 2 and not o["seed_only"][0]
    # a member 25 ns away or below 100 ADC is out too; the calibrated times use their own member offsets
    o = _times([(0, 100, 500, 1, 900), (1, 125, 100, 1, 300), (2, 102, 100, 1, 50), (3, 104, 100, 1, 300)])
    assert o["t_mean"][0] == pytest.approx(102.0) and int(o["n_members"][0]) == 2
    q = _members([(0, 100, 500, 1, 900), (1, 102, 100, 1, 300)])
    o = C.cluster_times(q["cl"], q["is_seed"], q["t"], q["tc"] - np.array([1.0, 3.0]), q["e"], q["k"], q["a"], q["found"], 1)
    assert o["t_seed_c"][0] == 99.0 and o["t_mean_c"][0] == pytest.approx((99 + 99) / 2) and o["t_mean"][0] == 101.0


def test_s1_seed_only():
    # every member fails the cut (pile-up, low amplitude, out of time): t_mean = t_ew = t_seed, flagged seed_only
    o = _times([(0, 100, 500, 2, 900), (1, 102, 100, 2, 300), (2, 103, 100, 1, 40), (3, 140, 100, 1, 500)])
    assert o["seed_only"][0] and int(o["n_members"][0]) == 1
    assert o["t_mean"][0] == o["t_ew"][0] == o["t_seed"][0] == 100.0     # the seed counts whatever its own h_k


def _wrapped(rng, n, comps, P=4.008):
    w = np.array([c[2] for c in comps])
    j = rng.choice(len(comps), n, p=w / w.sum())
    mu, sg = np.array([c[0] for c in comps]), np.array([c[1] for c in comps])
    return C.fold(rng.normal(mu[j], sg[j]), P)


def test_s1_synth_two():
    rng = np.random.default_rng(11)
    x = _wrapped(rng, 20000, [(0.0, 0.4, 0.7), (1.33, 0.4, 0.3)])
    c = C.discreteness(x, "phi", 4.008)
    assert c.k == 2
    rel = np.sort(C.fold(c.centres_abs - c.mu_c, 4.008))
    # centres: the 0.7 state (reported first) at 0 and the other at 1.33 ns, within 0.1 ns
    assert abs(c.seps[0] - 1.33) < 0.1 and abs(C.fold(c.centres_abs[0] - 0.0, 4.008)) < 0.1
    assert abs(C.fold(c.centres_abs[1] - 1.33, 4.008)) < 0.1
    # weights vs the truth: the Wilson 68 % interval is binomial only; the mixture fit scatters 1.6 x wider at this overlap
    # (20 seeds: sd 0.0051 vs Wilson 0.0032), so the plan's 'within the Wilson interval' is checked at 4 Wilson widths (2.5 fit sd)
    for w, lo, hi, tr in zip(c.weights, c.weight_lo, c.weight_hi, (0.7, 0.3)):
        assert w - 4 * lo <= tr <= w + 4 * hi


def test_s1_synth_one():
    rng = np.random.default_rng(12)
    c = C.discreteness(C.fold(rng.normal(0.2, 0.8, 20000), 4.008), "phi", 4.008)
    assert c.k == 1


def test_s1_synth_wrap():
    # one Gaussian at +1.95 ns, sigma 0.3, straddling +-2.004: one state after re-centring, not two peaks at +-2
    rng = np.random.default_rng(13)
    x = C.fold(rng.normal(1.95, 0.3, 20000), 4.008)
    assert (x < 0).mean() > 0.1
    c = C.discreteness(x, "phi", 4.008)
    assert c.k == 1 and abs(C.fold(c.mu_c - 1.95, 4.008)) < 0.02


def test_s1_offset_conv():
    # raw, tcal and tcal+rf phi of the same clusters: same k and separations; centres shifted by the offset mod P
    rng = np.random.default_rng(14)
    P = 4.00771
    n = 20000
    x = _wrapped(rng, n, [(1.6, 0.35, 0.65), (0.4, 0.35, 0.35)], P)
    tcal, rfo = -5.4851932731941515, 1.2415000200271606            # W598 TCAL and RFOFF
    assert C.offsets("tcal", ["W598"])[0] == pytest.approx(tcal)
    assert C.offsets("tcal+rf", ["W598"])[0] - tcal == pytest.approx(rfo)
    near = np.full(n, 100.0)
    tab = dict(t_seed=near + x, t_seed_c=near + x + tcal, t_rf_near=near, t_rf_near_c=near, P_meas=np.full(n, P),
               seed=np.zeros(n, np.int16), mod_name=np.array(["W598"]))
    tab["t_mean"] = tab["t_ew"] = tab["t_seed"]
    tab["t_mean_c"] = tab["t_ew_c"] = tab["t_seed_c"]
    cells = {cv: C.discreteness(C.phi(tab, "seed", cv), "phi", P) for cv in ("raw", "tcal", "tcal+rf")}
    assert {c.k for c in cells.values()} == {2}
    shifts = {"raw": 0.0, "tcal": tcal, "tcal+rf": tcal - rfo}
    for cv in ("tcal", "tcal+rf"):
        assert np.allclose(cells[cv].seps, cells["raw"].seps, atol=0.01)
        assert np.allclose(C.fold(cells[cv].centres_abs - cells["raw"].centres_abs - shifts[cv], P), 0, atol=0.02)
        # the shift of the raw fit equals the from-scratch fit
        sh = S1.shift_cell(cells["raw"], shifts[cv], P)
        assert np.allclose(C.fold(sh.centres_abs - cells[cv].centres_abs, P), 0, atol=0.02)
        assert abs(C.fold(sh.mu_c - cells[cv].mu_c, P)) < 1e-6


def test_s1_dt_ref():
    pw = np.ones(10, bool)
    mods = np.array([1, 2, 3, 4])
    t = np.array([100.0, 101.0, 102.0, 110.0])
    a = np.full(4, 500.0)
    # seed module 0 (not among the hits); three other hits -> median 102
    assert C.dt_ref(103.0, 0, mods[1:], t[1:], a[1:], pw) == pytest.approx(1.0)
    # two other hits -> dropped
    assert np.isnan(C.dt_ref(103.0, 0, mods[2:], t[2:], a[2:], pw))
    # the seed's own hit and low-amplitude hits do not count: 3 hits but one below 100 ADC -> dropped
    assert np.isnan(C.dt_ref(103.0, 1, mods, t, np.array([500.0, 500.0, 50.0, 500.0]), pw))
    assert C.dt_ref(103.0, 1, mods, t, a, pw) == pytest.approx(103.0 - 102.0)       # seed module 1: others 101, 102, 110 -> median 102


def test_s1_insufficient():
    rng = np.random.default_rng(15)
    x = C.fold(rng.normal(0.0, 0.3, 1999), 4.008)
    c = S1.fit(x, 4.008)
    assert c.n == 1999 and c.labels is None                           # no fit below the floor
    q = S1.make_row(24590, "0.73 GeV H2", "W1", "seed", "raw", 0, c, 1999, 0.5, 4.008, False)
    assert q["status"] == "insufficient"
    c2 = S1.fit(C.fold(rng.normal(0.0, 0.3, 2000), 4.008), 4.008)
    assert S1.make_row(24590, "0.73 GeV H2", "W1", "seed", "raw", 0, c2, 2000, 0.5, 4.008, False)["status"] == "continuous"
    # a must-report module prints its numbers at any size
    c3 = S1.fit(x, 4.008, must=True)
    q = S1.make_row(24590, "0.73 GeV H2", "W598", "seed", "raw", 0, c3, 1999, 0.5, 4.008, True)
    assert q["status"] == "insufficient" and q["k"] == 1 and q["mu_c"] != ""

import ts_s2_pedestal_states as S2

def test_s2_synth_levels():
    rng = np.random.default_rng(3)
    ped = np.concatenate([rng.normal(150.0, 0.8, 6000), rng.normal(152.5, 0.8, 4000)])
    row, cell = S2.cell_row(ped, 0.8)
    assert row["k"] == 2 and row["status"] == "multi-state"
    assert abs(row["seps"][0] - 2.5) < 0.1
    assert abs(row["centres_abs"][0] - 150.0) < 0.1 and abs(row["weights"][0] - 0.6) < 0.03


def test_s2_per_split(tmp_path):
    rng = np.random.default_rng(4)
    n = 3000
    ped = np.concatenate([rng.normal(150.0, 0.8, n), rng.normal(153.0, 0.8, n)])
    spl = np.repeat([0, 1], n)
    ev = np.arange(2 * n) + 1000
    sig = np.full(2 * n, 0.8)
    dped = np.zeros(2 * n)
    rows, pay = S2.analyse_module(ped, sig, dped, ev, spl, 24590, "W999", False)
    run = rows[0]
    assert run["k"] == 2 and run["split"] == "all"
    assert [r["k"] for r in rows[1:]] == [1, 1]
    assert run["split_dependent"] is True
    p = str(tmp_path / "s2.tsv")
    S2.write_tsv(rows, p)
    lines = [ln.rstrip("\n").split("\t") for ln in open(p) if not ln.startswith("#")]
    h = lines[0]
    assert lines[1][h.index("split_dependent")] == "True"
    assert lines[1][h.index("split")] == "all"


def test_s1_broad_background():
    # a narrow peak on 7 % flat background: one state, the flat part is rejected as broad
    rng = np.random.default_rng(16)
    n = 20000
    x = np.where(rng.random(n) < 0.07, rng.uniform(-2.004, 2.004, n), rng.normal(0.3, 0.1, n))
    c = C.discreteness(C.fold(x, 4.008), "phi", 4.008)
    assert c.k == 1 and c.reject == "broad"


def test_s1_refit_pruned():
    # two narrow peaks (0.7/0.3) on 7 % flat background: the broad third component is pruned, the surviving K=2 is refitted
    rng = np.random.default_rng(17)
    n = 30000
    u = rng.random(n)
    x = np.where(u < 0.07, rng.uniform(-2.004, 2.004, n),
                 np.where(u < 0.07 + 0.93 * 0.7, rng.normal(0.0, 0.1, n), rng.normal(1.2, 0.1, n)))
    c = C.discreteness(C.fold(x, 4.008), "phi", 4.008)
    assert c.k == 2 and c.reject == ""
    assert abs(c.weights.sum() - 1.0) < 1e-6 and c.posterior.shape[1] == 2
