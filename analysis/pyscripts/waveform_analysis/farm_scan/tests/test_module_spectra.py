"""Tests of FS/local/module_spectra.py (package F5): synthetic histograms (fit numbers equal fit_energy.fit_hists / fit_time.core, flags, PDF made),
and, when the pass-1 products and run tree are present, a sample of modules whose panel numbers equal the table entries.
Needs the analysis imports of fs_common.analysis() (prad2py on PYTHONPATH); skipped otherwise.  Run: pytest FS/tests/test_module_spectra.py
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
import fit_energy  # noqa: E402
import fit_time  # noqa: E402
import module_spectra as ms  # noqa: E402

PRODUCTS = FS / "out" / "local_pass1_20261219_0p73GeV_H2_23runs"
TREE = FS / "out" / "pass1_20261219"
RT = "0p73GeV_H2"


def synth():
    """Four modules: good, good, sparse (few counts), empty; CB-like energy axis (kS = 0.57) and a 400 x 10 ps time axis."""
    rng = np.random.default_rng(3)
    kS, bw = 0.57, 0.57 * 5.0
    edges = bw * np.arange(-40, 11)
    c = 0.5 * (edges[:-1] + edges[1:])
    names = np.array(["W3", "W1", "W2", "W4"])
    hist = np.zeros((4, c.size))
    for j, (a, s) in enumerate(((3000, 20.0), (800, 25.0))):
        hist[j] = rng.poisson(a * np.exp(-0.5 * ((c + 5.0) / s) ** 2))
    hist[2, 20] = 7
    mod = dict(modules=names, ep_mod=np.array([700.0, 700.0, 700.0, 700.0]), edges_mod=edges, hist_mod=hist, hist_mod_oos=hist,
               n_pool_mod=hist.sum(1).astype(int), kS=np.array(kS))
    tedges = np.linspace(-2, 2, 401)
    tc = 0.5 * (tedges[:-1] + tedges[1:])
    th = np.zeros((4, 400), np.int64)
    th[0] = rng.poisson(5000 * np.exp(-0.5 * (tc / 0.1) ** 2))
    th[1] = rng.poisson(300 * np.exp(-0.5 * (tc / 0.12) ** 2))
    th[2, 200] = 5
    tmod = dict(modules=names, edges=tedges, hist_all=th, hist_ep=th)
    return mod, tmod


def test_energy_fit_equals_fit_energy():
    mod, _ = synth()
    for method, ok_status in (("cb", ["ok", "ok", "fail", "no_data"]), ("gauss2s", ["ok", "ok", "fail", "no_data"])):
        ref = fit_energy.fit_hists(mod, method)
        fits = [ms.energy_fit(mod, j, method=method) for j in range(4)]
        for j, r in enumerate(fits):
            assert (math.isnan(r["mu"]) and math.isnan(ref["mu_x_oos"][j])) or r["mu"] == ref["mu_x_oos"][j]
            assert (math.isnan(r["sigma"]) and math.isnan(ref["sigma_oos"][j])) or r["sigma"] == ref["sigma_oos"][j]
        assert [r["status"] for r in fits] == ok_status
        assert fits[0]["res"] == pytest.approx(100 * ref["sigma_oos"][0] / (700.0 + ref["mu_x_oos"][0]))
        assert fits[0]["res_err"] > 0 and fits[0]["ndf"] > 0 and fits[0]["curve"] is not None
        assert fits[2]["curve"] is None and math.isnan(fits[2]["res"])
    assert ms.energy_fit(mod, 0)["method"] == "gauss2s" and ms.energy_fit(mod, 0)["window"] is not None      # default fit = gauss2s


def test_time_fit_equals_fit_time():
    _, tmod = synth()
    for j, st in enumerate(("ok", "ok", "sparse", "no_data")):
        r = ms.time_fit(tmod, j)
        ref = fit_time.core(tmod["hist_ep"][j], tmod["edges"])
        for k in ("n", "mu_ps", "sig_core_ps", "err_core_ps", "n_core"):
            assert (math.isnan(r[k]) and math.isnan(ref[k])) or r[k] == ref[k]
        assert r["status"] == st
    r = ms.time_fit(tmod, 0)
    assert 90 < r["sig_core_ps"] < 110 and r["curve"] is not None and r["ndf"] > 0


def test_order_and_pdf(tmp_path):
    mod, tmod = synth()
    idx = ms._order(mod["modules"])
    assert [str(mod["modules"][i]) for i in idx] == ["W1", "W2", "W3", "W4"]
    ef = [ms.energy_fit(mod, j) for j in idx]
    tf = [ms.time_fit(tmod, j) for j in idx]
    out = tmp_path / "s.pdf"
    with ms.PdfPages(out) as pdf:
        assert ms.pages(ef, ms.draw_energy, set(), "t", pdf, 1) == 1
        assert ms.pages(tf, ms.draw_time, {"W1"}, "t", pdf, 2) == 1
    assert out.stat().st_size > 5000


real = pytest.mark.skipif(not (PRODUCTS.exists() and (TREE / RT).exists()), reason="pass-1 products or run tree absent")


@real
def test_panel_numbers_equal_table_entries():
    fc.ALLOW_MIXED = True
    try:
        rt, emod, tmod, er, tr, _ = ms.load_inputs(RT, PRODUCTS, TREE)
    finally:
        fc.ALLOW_MIXED = False
    names = np.asarray(emod["modules"]).astype(str)
    live = [j for j in range(len(names)) if emod["n_pool_mod"][j] > 0]
    sample = sorted(set(live[::25] + [int(np.flatnonzero(names == w)[0]) for w in fc.WATCH]))
    method = next(iter(er.values())).get("fit", "cb")             # the table's own fit (gauss2s since 20261230)
    ef = [ms.energy_fit(emod, j, method=method) for j in sample]
    tf = [ms.time_fit(tmod, j) for j in sample]
    n, bad, msg = ms.check_tables(ef, tf, er, tr)
    assert n == (7 if method == "gauss2s" else 6) * len(sample)
    assert bad == 0, msg
