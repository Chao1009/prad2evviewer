"""Tests of FS/local/fit_comparison.py (package F5): synthetic spectra, both fits run (CB and iterated Gaussian +-2 sigma), the ordering and the >thr sigma
marker, the pool fits, and the PDF is produced.  Needs the analysis imports of fs_common.analysis() (prad2py); skipped otherwise.
Run: pytest FS/tests/test_fit_comparison.py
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
    fc.analysis()
except ImportError as e:   # pragma: no cover
    pytest.skip(f"analysis imports unavailable: {e}", allow_module_level=True)
import fit_comparison as fcmp  # noqa: E402

BW, EP, KS = 20.0, 2237.0, 1.0


def synth():
    """Four modules on an x = E - E'_M axis: clean Gaussians (W3, W1), a Gaussian with a large Moller-like peak below it (W2: the fits can differ), an empty one (W4);
    a pool histogram of the same kind on a +-800 MeV axis."""
    rng = np.random.default_rng(5)
    edges = np.arange(-460.0, 341.0, BW)
    c = 0.5 * (edges[:-1] + edges[1:])
    hist = np.zeros((4, c.size))
    hist[0] = rng.poisson(3000 * np.exp(-0.5 * (c / 38.0) ** 2))
    hist[1] = rng.poisson(900 * np.exp(-0.5 * (c / 40.0) ** 2))
    hist[2] = rng.poisson(60000 * np.exp(-0.5 * (c / 38.0) ** 2) + 50000 * np.exp(-0.5 * ((c + 110.0) / 30.0) ** 2))
    pe = np.arange(-800.0, 801.0, BW)
    pc = 0.5 * (pe[:-1] + pe[1:])
    pool = rng.poisson(2e5 * np.exp(-0.5 * (pc / 38.0) ** 2))
    return dict(modules=np.array(["W3", "W1", "W2", "W4"]), ep_mod=np.full(4, EP), edges_mod=edges, hist_mod_oos=hist, hist_mod=hist,
                n_pool_mod=hist.sum(1).astype(int), kS=np.array(KS), edges_pool=pe, hist_pool_oos=pool, hist_pool=pool)


def test_both_fits_and_order():
    mod = synth()
    rows = fcmp.compare_modules(mod, range(4), thr=3.0)
    by = {r["module"]: r for r in rows}
    for m in ("W3", "W1", "W2"):
        assert by[m]["cb"]["status"] == "ok" and by[m]["g2"]["status"] in ("ok", "nonconv")
        assert math.isfinite(by[m]["cb"]["res"]) and math.isfinite(by[m]["g2"]["res"])
    assert not by["W4"]["differ"] and not math.isfinite(by["W4"]["z"])
    assert rows[-1]["module"] == "W4"                              # undefined difference last
    zs = [abs(r["z"]) for r in rows if math.isfinite(r["z"])]
    assert zs == sorted(zs, reverse=True)                          # |d|/sigma descending


def test_diff_sigma():
    ok = dict(res=2.0, res_err=0.3)
    assert fcmp.diff_sigma(ok, dict(res=2.5, res_err=0.4))[1] == pytest.approx(1.0)
    assert math.isnan(fcmp.diff_sigma(ok, dict(res=float("nan"), res_err=0.4))[1])
    assert math.isnan(fcmp.diff_sigma(dict(res=2.0, res_err=float("nan")), dict(res=2.5, res_err=float("nan")))[1])


def test_pool_fits():
    mod = synth()
    p = fcmp.pool_fits(mod["hist_pool_oos"], mod["edges_pool"], KS, EP)
    assert p["cb"]["status"] == "ok" and p["g2"]["status"] == "ok"
    assert p["cb"]["res"] == pytest.approx(100 * 38.0 / EP, rel=0.05) and p["g2"]["res"] == pytest.approx(100 * 38.0 / EP, rel=0.05)
    assert math.isfinite(p["ref"])


def test_pdf(tmp_path):
    mod = synth()
    splits = [dict(run=1, res_cb_oos=1.70 + 0.01 * k, res_g2_oos=1.75 + 0.01 * k, eprime=EP) for k in range(6)]
    pf = fcmp.pool_fits(mod["hist_pool_oos"], mod["edges_pool"], KS, EP)
    per_run = [dict(run=1, i=2.5, cb=pf["cb"], g2=pf["g2"])]
    out = tmp_path / "fit_comparison_test.pdf"
    res = fcmp.build_pdf(out, "synth", mod, range(4), EP, splits, per_run, dict(cb=1.7, cb_se=0.01, g2=1.75, g2_se=0.01), ["synthetic"], thr=3.0)
    assert out.exists() and out.stat().st_size > 5000 and out.stat().st_size < 5e6
    assert res["pages"] == 5 and res["stats"]["n"] == 3 and res["stats"]["n_both"] == 3      # cover, 2 pool, split, 1 module page; W4 has no events
