"""Tests of job/red_time.py (time reducer).  The slow ones run the local chain on run 24590 (about 2 min) and skip when the local
inputs under analysis/pyscripts/output are absent.  Reference numbers: cluster_time/ct_seed_resolution{,_ep}_20261219.tsv."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "job"))
import red_time as R                                      # noqa: E402

WA = FS.parent
PYS = WA.parent
RUN = 24590
BM = PYS / "output/energy_resolution/scan/0p73GeV_H2/run_24590.npz"
RFD = PYS / "output/timing_states/rf"
REP = PYS / "output/cluster_time/ep_report/0p73GeV_H2"
have = BM.exists() and RFD.exists() and (REP / "thr_clusters.npz").exists()
slow = pytest.mark.skipif(not have, reason="local inputs absent")


def ref_sigma(tsv, run):
    with open(WA / "cluster_time" / tsv) as f:
        rows = csv.DictReader((ln for ln in f if not ln.startswith("# ")), delimiter="\t")
        return next(float(r["sig_core_ps"]) for r in rows if r["table"] == "run" and r["run"] == str(run))


@pytest.fixture(scope="module")
def reduced(tmp_path_factory):
    w = tmp_path_factory.mktemp("sup_wd")
    mod, rows = R.time_reduce(BM, RFD, REP, RUN, "0p73GeV_H2", list(range(10, 101, 10)), work=w)
    return w, mod, rows


def row(rows, table):
    return next(r for r in rows if r["table"] == table)


def test_labels():
    assert R._label("empty_2p24") == "2.24 GeV H2" and R._label("3p49GeV_H2_old") == "3.49 GeV H2 old"


@slow
def test_sigma_core_matches_local(reduced):
    _, _, rows = reduced
    assert abs(row(rows, "run_all")["sig_core_ps"] - ref_sigma("ct_seed_resolution_20261219.tsv", RUN)) <= 0.1
    assert abs(row(rows, "run_ep")["sig_core_ps"] - ref_sigma("ct_seed_resolution_ep_20261219.tsv", RUN)) <= 0.1
    assert row(rows, "run_all")["status"] == row(rows, "run_ep")["status"] == "ok"
    assert [r["split"] for r in rows if r["table"] == "split"] == list(range(10, 101, 10))


@slow
def test_binned_histogram_sigma(reduced):
    from importlib import import_module
    _, mod, rows = reduced
    K = import_module("ct_common")
    c = 0.5 * (mod["edges"][1:] + mod["edges"][:-1])
    for tag, tab in (("all", "run_all"), ("ep", "run_ep")):
        h = mod[f"hist_{tag}"].sum(0)
        assert h.sum() <= mod[f"n_{tag}"].sum() and h.sum() >= 0.999 * mod[f"n_{tag}"].sum()
        s = K.gauss_core(np.repeat(c, h))[1] * 1e3
        assert abs(s - row(rows, tab)["sig_core_ps"]) < 2.0
    assert mod["hist_all"].shape == (1152, 400) and mod["modules"].shape == (1152,)
    assert np.all(np.hypot(mod["sin_all"], mod["cos_all"]) <= mod["n_all"] + 1e-6)


@slow
def test_globals_restored_and_no_write_to_output(reduced):
    import ts_common as C
    assert C.RF_DIR == str(PYS / "output/timing_states/rf") and C.CACHE == str(PYS / "output/timing_states")
    assert RUN in C.RUN_TYPE and R.K.OUT == str(PYS / "output/cluster_time")


@slow
def test_no_thr_clusters_gives_no_ep(reduced, tmp_path):
    w, _, _ = reduced
    empty = tmp_path / "ep_report" / "0p73GeV_H2"
    empty.mkdir(parents=True)
    _, rows = R.time_reduce(BM, RFD, empty, RUN, "empty_0p73", [10], work=w)         # all-cluster table is cached in w
    assert row(rows, "run_ep")["status"] == "no_ep" and row(rows, "run_ep")["n"] == 0
    assert row(rows, "run_all")["status"] == "ok" and row(rows, "run_all")["rt"] == "empty_0p73"


def test_globals_restored_on_failure(tmp_path):
    import ts_common as C
    before = (C.BSCAN_GLOB, C.RF_DIR, C.CACHE, C.PYS, dict(C.RUN_TYPE), dict(R.K.EP_CFG), R.K.OUT, R.K.EP_DIR)
    with pytest.raises(Exception):
        R.time_reduce(tmp_path / "nope" / "run_1.npz", tmp_path, tmp_path, 999999, "0p73GeV_H2", [1], work=tmp_path)
    assert before == (C.BSCAN_GLOB, C.RF_DIR, C.CACHE, C.PYS, dict(C.RUN_TYPE), dict(R.K.EP_CFG), R.K.OUT, R.K.EP_DIR)
