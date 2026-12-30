"""Tests of fit_energy.gauss2s (iterated Gaussian +-2 sigma, elastic-peak seed) on synthetic x = E - E'_M histograms: pure Gaussian, Gaussian plus a
Moller-like secondary peak below it (gauss2s recovers sigma within its errors, the single Crystal Ball does not), seed rule, failure flags, window
and convergence bookkeeping, fit_hists / module_rows column consistency.  Needs the analysis imports of fs_common.analysis() (prad2py); skipped otherwise.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "local"))
sys.path.insert(0, str(FS / "job"))
import fs_common as fc  # noqa: E402

try:
    BM = fc.analysis()[2]
except ImportError as e:   # pragma: no cover
    pytest.skip(f"analysis imports unavailable: {e}", allow_module_level=True)
import fit_energy as fe  # noqa: E402

BW, EP, SIG = 20.0, 2237.0, 38.0
EDGES = np.arange(-460.0, 341.0, BW)
C = 0.5 * (EDGES[:-1] + EDGES[1:])


def hist(seed=0, n_el=200000, sig=SIG, moller=None):
    """Elastic Gaussian (mean 0) plus an optional Moller-like Gaussian (amplitude ratio, mean, sigma) and a flat low-x background."""
    rng = np.random.default_rng(seed)
    x = [rng.normal(0.0, sig, n_el), rng.uniform(-460, -100, n_el // 60)]
    if moller:
        r, mu, s = moller
        x.append(rng.normal(mu, s, int(n_el * r)))
    return np.histogram(np.concatenate(x), EDGES)[0].astype(float)


def sigma_err(g):
    """Error of sigma (MeV) from the res_err (res = 100 sigma / (E' + mu); the mu part is negligible here)."""
    return g["res_err"] / 100.0 * (EP + g["mu"])


def test_pure_gaussian():
    g = fe.gauss2s(C, hist(), BW, EP)
    assert g["status"] == "ok" and g["conv"] and g["iters"] <= 10
    assert abs(g["sigma"] - SIG) < 4 * sigma_err(g) and abs(g["mu"]) < 4 * sigma_err(g) + 1
    assert g["res"] == pytest.approx(100 * g["sigma"] / (EP + g["mu"])) and g["res_err"] > 0 and g["ndf"] > 0
    lo, hi = g["window"]
    assert abs((hi - lo) - 4 * g["sigma"]) < 2 * BW and lo < g["mu"] < hi      # window = bins within mu +- 2 sigma (edges on the bin grid)


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("moller", [(0.6, -250.0, 45.0), (1.5, -300.0, 45.0)])      # second: the Moller peak is HIGHER than the elastic one
def test_moller_peak_gauss2s_recovers_sigma_cb_does_not(seed, moller):
    y = hist(seed, moller=moller)
    g = fe.gauss2s(C, y, BW, EP)
    _, s_cb = BM.cb_single(C, y, EDGES[0], EDGES[-1], BW, 1.0, 0.0)
    assert g["status"] == "ok"
    assert abs(g["sigma"] - SIG) < 4 * sigma_err(g)
    assert abs(s_cb - SIG) > 1.0 and abs(s_cb - SIG) > 5 * abs(g["sigma"] - SIG)


def test_seed_takes_highest_x_prominent_peak():
    y = hist(moller=(1.5, -300.0, 45.0))
    mu0, s0, valley = fe.g2_seed(C, y, BW)
    assert abs(mu0) <= BW and 0.5 * SIG < s0 < 1.6 * SIG and -300 < valley < -100          # the elastic bin, not the (larger) Moller bin at x = -300
    assert fe.g2_seed(C, np.zeros_like(y), BW)[0] == C[0]          # empty: no crash (argmax of zeros)


def test_flags_empty_sparse_nonconverged(monkeypatch):
    assert fe.gauss2s(C, np.zeros(C.size), BW, EP)["status"] == "empty"
    y = np.zeros(C.size)
    y[C.size // 2] = 20.0                                           # 20 counts in one bin
    g = fe.gauss2s(C, y, BW, EP)
    assert g["status"] == "few" and math.isnan(g["sigma"]) and math.isnan(g["res"])
    monkeypatch.setattr(fe, "G2_MAX_ITER", 1)
    g = fe.gauss2s(C, hist(), BW, EP)
    assert g["status"] == "nonconv" and not g["conv"] and g["iters"] == 1 and math.isfinite(g["sigma"])      # values kept, flagged


def test_fit_hists_methods_and_columns():
    y = np.vstack([hist(0, moller=(0.6, -250.0, 45.0)), hist(1), np.zeros(C.size)])
    mod = dict(modules=np.array(["W2", "W1", "W3"]), ep_mod=np.full(3, EP), edges_mod=EDGES, hist_mod=y, hist_mod_oos=y,
               n_pool_mod=y.sum(1).astype(int), kS=np.array(1.0))
    g, cb = fe.fit_hists(mod), fe.fit_hists(mod, "cb")
    both = fe.fit_hists_both(mod, "gauss2s")
    assert np.array_equal(g["sigma_oos"], both["sigma_oos"], equal_nan=True) and np.array_equal(cb["sigma_oos"], both["cb"]["sigma_oos"], equal_nan=True)
    assert abs(g["sigma_oos"][0] - SIG) < 1.0 and abs(cb["sigma_oos"][0] - SIG) > 1.0 and math.isnan(g["sigma_oos"][2])
    cols = fe._g2cols(both, "_oos", 3)
    assert list(cols["fit_status_oos"]) == ["ok", "ok", "empty"] and cols["conv_g2_oos"].tolist() == [1, 1, 0] and cols["n_win_g2_oos"][0] > 1e5


def test_valley_rule_clips_window_at_resolved_secondary_peak():
    """Moller-like hump 3.5 sigma below the elastic peak, valley resolved: the window never extends below the valley."""
    y = hist(0, moller=(0.8, -3.5 * SIG, SIG))
    mu0, s0, valley = fe.g2_seed(C, y, BW)
    assert -3.5 * SIG < valley < 0
    g = fe.gauss2s(C, y, BW, EP)
    assert g["window"][0] >= valley - BW / 2 and g["status"] in ("ok", "nonconv")
    assert abs(g["sigma"] - SIG) < 0.25 * SIG
