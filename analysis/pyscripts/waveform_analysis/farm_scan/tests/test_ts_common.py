"""Tests of timing_states/ts_common.nearest_next: empty A-edge input (no match) and the non-empty path unchanged."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

WA = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(WA / "timing_states"))
import ts_common as C                                     # noqa: E402


def nearest_next_orig(t, evk, ev_a, ta):
    """Copy of the pre-fix function (non-empty reference)."""
    t = np.asarray(t, dtype=np.float64)
    evk = np.asarray(evk, dtype=np.int64)
    K = ev_a.astype(np.float64) * C.KEY + ta
    i = np.searchsorted(K, evk * C.KEY + t)
    ip, inx = i - 1, i
    okp = (ip >= 0) & (ev_a[np.clip(ip, 0, len(K) - 1)] == evk)
    okn = (inx < len(K)) & (ev_a[np.clip(inx, 0, len(K) - 1)] == evk)
    tp = np.where(okp, ta[np.clip(ip, 0, len(K) - 1)], np.nan)
    tn = np.where(okn, ta[np.clip(inx, 0, len(K) - 1)], np.nan)
    dp = np.where(okp, t - tp, np.inf)
    dn = np.where(okn, tn - t, np.inf)
    t_near = np.where(dn < dp, tn, tp)
    t_near = np.where(okp | okn, t_near, np.nan)
    gap = np.where(okp & okn, tn - tp, 0.0) >= C.SP_HI
    return t_near, tn, ~okn | gap


def test_empty_edges():
    for n in (3, 0):
        t = np.linspace(10.0, 50.0, n)
        near, nxt, miss = C.nearest_next(t, np.arange(n), np.zeros(0, np.int64), np.zeros(0))
        assert near.shape == nxt.shape == miss.shape == (n,)
        assert near.dtype == nxt.dtype == np.float64 and miss.dtype == bool
        assert np.isnan(near).all() and np.isnan(nxt).all() and miss.all()


def test_nonempty_unchanged():
    ev_a = np.array([0, 0, 0, 2, 2], np.int64)
    ta = np.array([10.0, 20.0, 200.0, 30.0, 40.0])
    t = np.array([5.0, 12.0, 18.0, 100.0, 250.0, 35.0, 90.0, 20.0])
    evk = np.array([0, 0, 0, 0, 0, 2, 1, 3])
    got = C.nearest_next(t, evk, ev_a, ta)
    exp = nearest_next_orig(t, evk, ev_a, ta)
    for g, e in zip(got, exp):
        assert g.dtype == e.dtype
        np.testing.assert_array_equal(g, e)
    assert got[1][1] == 20.0 and got[2][3] and np.isnan(got[0][6])
