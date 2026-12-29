"""Pass-1 failure modes A and B (CHANGES_20261225.md, 2026-12-28): an error in a BM report pool worker ends the job within seconds instead
of a hang to the wall-time limit, and a position correction without a populated map bin is skipped (flagged) under PC_SPARSE_SKIP."""
import json
import os
import signal
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pytest

JOB = Path(__file__).resolve().parent.parent / "job"
sys.path.insert(0, str(JOB))
import reduce_run as rr  # noqa: E402
from test_job import args, fakes  # noqa: E402,F401  (fixture)

rr.to_wa_paths()
import energy_resolution_benchmark as BM  # noqa: E402

REAL_BM_REPORT = rr.bm_report                         # test_job's fakes fixture replaces it

pytestmark = pytest.mark.skipif(not hasattr(os, "fork"), reason="the report pool forks")


def sparse_pc_job():
    """pc_job arguments of a pool with 10 training clusters in one module: no map bin reaches PC_MIN_FIT."""
    geo = dict(x=np.array([100.0]), y=np.array([0.0]), sx=np.array([20.77]), sy=np.array([20.75]), hz=5646.0, ebeam=736.0)
    ep = BM.e_elastic(BM.theta_deg(geo["x"], geo["y"], geo["hz"]), geo["ebeam"], BM.pool_mass("0p73GeV_H2"))
    pool = dict(seed=np.zeros(10, np.int64), x=np.full(10, 101.0), y=np.full(10, 1.0))
    return pool, np.full(10, ep[0]), geo, "0p73GeV_H2", 1.0, 1.0


def _exit(a):
    sys.exit(f"[ERROR] forced in task {a}")


def _die(a):
    if a == 1:
        os.kill(os.getpid(), signal.SIGKILL)
    time.sleep(0.2)
    return a


def _slow(path):
    Path(path).write_text(str(os.getpid()))
    time.sleep(8)


@pytest.mark.parametrize("busy", [True, False])
def test_killed_worker_exits_promptly(tmp_path, busy):
    """SIGKILL of the busy or of the idle worker: WorkerError and out of the with block within seconds (an idle worker killed in
    inqueue.get() holds the queue lock that Pool.terminate() waits on)."""
    f = tmp_path / "pid"
    t0 = time.monotonic()
    with pytest.raises(BM.WorkerError), BM.Workers(2) as w:
        threading.Timer(1.0, lambda: os.kill(next(p.pid for p in w.pool._pool if (p.pid == int(f.read_text())) == busy),
                                             signal.SIGKILL)).start()
        w.map(_slow, [str(f)])
    assert time.monotonic() - t0 < 20                  # idle case: 1 s timer + <= 1 s poll + the 10 s bounded terminate()


def test_workers_same_results():
    with BM.Workers(2) as w:
        assert w.map(abs, [-3, 2, -1], chunksize=1) == [3, 2, 1] and w.map(abs, range(-20, 0)) == list(range(20, 0, -1))


@pytest.mark.parametrize("fn", [_exit, _die])
def test_worker_failure_raises_promptly(fn):
    t0 = time.monotonic()
    with pytest.raises(BM.WorkerError), BM.Workers(2) as w:
        w.map(fn, [0, 1, 2, 3])
    assert time.monotonic() - t0 < 10


def test_no_populated_bin_fatal_without_skip(monkeypatch):
    """The pass-1 hang: fit_map's sys.exit inside pc_job (a pool worker).  Now WorkerError in the parent, at once."""
    monkeypatch.setattr(BM, "PC_SPARSE_SKIP", False)
    t0 = time.monotonic()
    with pytest.raises(BM.WorkerError, match="no populated map bin"), BM.Workers(2) as w:
        w.map(BM.pc_job, [sparse_pc_job()])
    assert time.monotonic() - t0 < 10


def test_no_populated_bin_skipped(monkeypatch, capfd):
    monkeypatch.setattr(BM, "PC_SPARSE_SKIP", True)
    with BM.Workers(2) as w:
        pc, = w.map(BM.pc_job, [sparse_pc_job()])
    assert pc["skipped"] and pc["own"] == {} and (pc["R"] == 1).all() and pc["n_train"] == 10
    assert "[WARN] position correction skipped: no populated map bin" in capfd.readouterr().out


def test_calib_flags():
    assert rr.calib_flags([]) == {"poscorr": "ok", "gains": "ok"}
    assert rr.calib_flags([("poscorr", False, (0, 0)), ("gains", True, 24918)]) == {"poscorr": "skipped_oos", "gains": "unity"}
    assert rr.calib_flags([("poscorr", False, (0, 0)), ("poscorr", True, (0, 0))])["poscorr"] == "skipped"


def test_job_fails_fast_on_report_worker_error(tmp_path, fakes, monkeypatch):     # noqa: F811
    """reduce_run with the real bm_report: a forced error in the position-correction worker fails the job within seconds, no manifest."""
    monkeypatch.setattr(rr, "bm_report", REAL_BM_REPORT)

    def forced(*a, **k):
        sys.exit("[ERROR] position correction: forced")

    def report(scan_dir, gates, out_root):
        with BM.Workers(BM.NPROC) as w:
            w.map(BM.pc_job, [sparse_pc_job()])
    monkeypatch.setattr(BM, "fit_map", forced)
    monkeypatch.setattr(BM, "report", report)
    t0 = time.monotonic()
    with pytest.raises(BM.WorkerError, match="forced"):
        rr.main(args(tmp_path))
    assert time.monotonic() - t0 < 20
    assert not (tmp_path / "o" / "empty_0p73" / "run_24590" / "manifest.json").exists()


def test_job_records_calib_flags(tmp_path, fakes, monkeypatch):     # noqa: F811
    """The real bm_report with a report whose position correction was skipped: manifest calib flags."""
    monkeypatch.setattr(rr, "bm_report", REAL_BM_REPORT)

    def report(scan_dir, gates, out_root):
        assert BM.PC_SPARSE_SKIP
        BM.CALIB_SKIPS.append(("poscorr", True, (0, 0)))
        (Path(out_root) / "0p73GeV_H2").mkdir(parents=True, exist_ok=True)
        (Path(out_root) / "0p73GeV_H2" / "thr_clusters.npz").write_bytes(b"x")
    monkeypatch.setattr(BM, "report", report)
    assert rr.main(args(tmp_path)) == 0
    mf = json.loads((tmp_path / "o" / "empty_0p73" / "run_24590" / "manifest.json").read_text())
    assert mf["calib"] == {"poscorr": "skipped", "gains": "ok"}

