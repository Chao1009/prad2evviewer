"""Tests of FS/local (package F3, slice 5) on the fetched 24590 output: Wilson rows, watch-list rows, Table 21 row, binned vs in-job time
resolution, provenance refusal, and an empty-target run type (no_ep rows) through the whole chain.
Data: FS/out/mac_20261219/0p73GeV_H2/run_24590 (or the out tree in $FS_TEST_OUT); the tests skip when it is absent.  Run: pytest FS/tests/test_local.py
"""
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "local"))
sys.path.insert(0, str(FS / "job"))
import fs_common as fc  # noqa: E402
import fs_io  # noqa: E402
import fit_energy  # noqa: E402
import fit_time  # noqa: E402
import plots  # noqa: E402
import rates  # noqa: E402

SRC = Path(os.environ.get("FS_TEST_OUT", FS / "out" / "mac_20261219"))
RT, RUN = "0p73GeV_H2", 24590
pytestmark = pytest.mark.skipif(not (SRC / RT / f"run_{RUN}" / "manifest.json").exists(), reason="no fetched 24590 output")


@pytest.fixture(scope="module")
def tree(tmp_path_factory):
    d = tmp_path_factory.mktemp("out") / "tag"
    shutil.copytree(SRC / RT / f"run_{RUN}", d / RT / f"run_{RUN}")
    return d


@pytest.fixture(scope="module")
def rt(tree):
    return fc.RT(tree, RT, quiet=True)


def _num(rows, key):
    return np.array([fc.fl(r[key]) for r in rows])


def test_wilson_rows(rt):
    for rows in (rates.module_rows(rt), rates.run_rows(rt), rates.modrun_rows(rt), rates.slice_rows(rt)):
        pcts = [k[:-4] for k in rows[0] if k.endswith("_pct")]
        assert pcts
        for name in pcts:
            pct, lo, hi = (_num(rows, f"{name}_{q}") for q in ("pct", "lo", "hi"))
            ok = np.isfinite(pct)
            assert np.all(np.isfinite(lo[ok]) & np.isfinite(hi[ok])), name
            assert np.all(lo[ok] <= pct[ok] + 1e-9) and np.all(pct[ok] <= hi[ok] + 1e-9), name
    w = fc.wilson_pct(0, 0)
    assert all(math.isnan(x) for x in w)


def test_watchlist_rows(rt):
    tables = {"rates_module": rates.module_rows(rt), "energy_module": fit_energy.module_rows(rt)}
    for name, rows in tables.items():
        w = [r for r in rows if r["watch"] == 1]
        assert sorted(r["module"] for r in w) == sorted(fc.WATCH), name
    mr = rates.modrun_rows(rt)
    assert sorted(r["module"] for r in mr if r["watch"] == 1) == sorted(fc.WATCH)
    sl = [r for r in rates.slice_rows(rt) if r["kind"] == "module_rt" and r["watch"] == 1]
    assert len(sl) == 5 * 10


def test_table21(rt):
    rows = fit_energy.table21_rows(rt)
    r = [x for x in rows if x["kind"] == "run" and x["source"] == "job" and int(x["run"]) == RUN][0]
    assert r["status"] == "ok"
    assert math.isfinite(r["res_cb_oos"]) and math.isfinite(r["res_cb_oos_se"]) and r["res_cb_oos_se"] > 0
    assert 2.0 < r["res_cb_oos"] < 5.0
    t = [x for x in rows if x["kind"] == "rt"][0]
    assert t["n_runs"] == 1 and math.isfinite(t["res_cb_oos"])


def test_time_consistency(rt):
    rows = [r for r in fit_time.run_rows(rt) if r["status"] == "ok" and r["status_injob"] == "ok"]
    assert {r["sample"] for r in rows} == {"all", "ep"}
    for r in rows:
        assert abs(r["diff_ps"]) < 2.0, r


def test_mixed_git_hash_refused(tree, tmp_path):
    t = tmp_path / "mix"
    shutil.copytree(tree, t)
    shutil.copytree(t / RT / f"run_{RUN}", t / RT / "run_99999")
    mp = t / RT / "run_99999" / "manifest.json"
    m = json.loads(mp.read_text())
    m["header"]["git_hash"] = "0" * 40
    mp.write_text(json.dumps(m))
    with pytest.raises(fc.ProvenanceError, match="git_hash"):
        fc.RT(t, RT, quiet=True)
    p = subprocess.run([sys.executable, str(FS / "local" / "merge.py"), str(t), "--out-dir", str(tmp_path / "o")], capture_output=True, text=True)
    assert p.returncode != 0 and "git_hash" in p.stderr
    mp.unlink()                                          # no manifest: the run is skipped and listed, not merged
    r = fc.RT(t, RT, quiet=True)
    assert r.runs == [RUN] and r.skipped == ["run_99999"]


def _make_empty_run(src_run: Path, dst: Path, rt_name: str):
    """An empty-target run: zero-width energy histograms and a no_ep row, empty e-p time sample, everything else as the real run."""
    shutil.copytree(src_run, dst)
    man = json.loads((dst / "manifest.json").read_text())
    for fn in man["files"]:
        h = fs_io.read_header(dst / fn)
        h["rt"] = rt_name
        if fn.endswith(".npz"):
            _, z = fs_io.load_npz(dst / fn)
            if fn == "energy_mod.npz":
                n = len(z["modules"])
                z = dict(modules=z["modules"], ep_mod=np.zeros(n), edges_mod=np.zeros(0), hist_mod=np.zeros((n, 0), np.int64),
                         hist_mod_oos=np.zeros((n, 0), np.int64), under_mod=np.zeros(n, np.int64), over_mod=np.zeros(n, np.int64),
                         under_mod_oos=np.zeros(n, np.int64), over_mod_oos=np.zeros(n, np.int64), n_pool_mod=np.zeros(n, np.int64),
                         edges_pool=np.zeros(0), hist_pool=np.zeros(0, np.int64), hist_pool_oos=np.zeros(0, np.int64),
                         n_pool=np.array(0), kE=np.array(np.nan), kS=np.array(np.nan))
            if fn == "time_mod.npz":
                z["hist_ep"] = np.zeros_like(z["hist_ep"])
                z["n_ep"] = np.zeros_like(z["n_ep"])
            fs_io.save_npz(dst / fn, h, **z)
        else:
            _, rows = fs_io.read_tsv(dst / fn)
            if fn == "energy_run.tsv":
                rows = [dict(kind="run", run=RUN, status="no_ep", n_splits=0, n_pool=0)]
            if fn == "time_run.tsv":
                rows = [r if r["table"] != "run_ep" else dict(r, status="no_ep", n=0, sig_core_ps="", err_core_ps="") for r in rows]
            fs_io.write_tsv(dst / fn, h, rows)
        man["files"][fn]["size"] = (dst / fn).stat().st_size
    man["header"]["rt"] = rt_name
    (dst / "manifest.json").write_text(json.dumps(man))


def test_empty_rt_no_crash(tree, tmp_path):
    t = tmp_path / "empty"
    _make_empty_run(tree / RT / f"run_{RUN}", t / "empty_0p73" / f"run_{RUN}", "empty_0p73")
    shutil.copytree(tree / RT, t / RT)                   # a normal rt beside it
    out = tmp_path / "prod"
    rts = fc.load_all(t, quiet=True)
    assert [r.rt for r in rts] == ["0p73GeV_H2", "empty_0p73"]
    e = [r for r in rts if r.rt == "empty_0p73"][0]
    t21 = fit_energy.table21_rows(e)
    assert [x["status"] for x in t21 if x["kind"] == "run"] == ["no_ep"]
    assert [x["status"] for x in t21 if x["kind"] == "rt"] == ["no_ep"]
    assert all(math.isnan(r["sigma"]) and r["status"] == "no_ep" for r in fit_energy.module_rows(e))
    assert {r["status"] for r in fit_time.run_rows(e) if r["sample"] == "ep"} == {"no_ep"}
    for rt_ in rts:                                      # every table of both rts (time_module of the live rt is skipped: 13 s)
        for kind, rows in (("energy_module", fit_energy.module_rows(rt_)), ("table21", fit_energy.table21_rows(rt_)),
                           ("time_module", fit_time.module_rows(rt_) if rt_ is e else []), ("time_run", fit_time.run_rows(rt_)),
                           ("rates_module", rates.module_rows(rt_)), ("rates_run", rates.run_rows(rt_)),
                           ("rates_slice", rates.slice_rows(rt_))):
            fc.write_table(out, rt_, "tag", kind, rows)
    fc.write_table(out, e, "tag", "rates_modrun", rates.modrun_rows(e))
    assert plots.build_pdf(out, "empty_0p73").exists()
    # one empty and one live run of the same rt sum to the live run
    live = fc.RT(tree, RT, quiet=True).run_mod(RUN, "energy")
    _, emp = fs_io.load_npz(t / "empty_0p73" / f"run_{RUN}" / "energy_mod.npz")
    s = fc.sum_mods([live, emp])
    assert np.array_equal(s["hist_mod"], live["hist_mod"])


def test_stage2_chunk_kept_apart(tree, tmp_path):
    t = tmp_path / "s2"
    shutil.copytree(tree, t)
    run, rep = t / RT / f"run_{RUN}", t / RT / "report_1"
    rep.mkdir()
    for fn in ("energy_mod.npz", "energy_run.tsv"):
        shutil.copy(run / fn, rep / fn)
    h, rows = fs_io.read_tsv(rep / "energy_run.tsv")
    fs_io.write_tsv(rep / "energy_run.tsv", h, [dict(r, chunk="1") for r in rows])
    man = json.loads((run / "manifest.json").read_text())
    man["files"] = {k: v for k, v in man["files"].items() if k in ("energy_mod.npz", "energy_run.tsv")}
    (rep / "manifest.json").write_text(json.dumps(man))
    r = fc.RT(t, RT, quiet=True)
    assert list(r.chunks) == ["1"] and r.runs == [RUN]
    assert all(x["chunk"] == "1" for x in r.stage2_rows()) and "chunk" not in r.rows("energy_run")[0]
    t21 = fit_energy.table21_rows(r)
    assert {x["source"] for x in t21} == {"job", "stage2"}
    assert {x["source"] for x in fit_energy.module_rows(r)} == {"job", "stage2"}


def test_sum_mods_axis_majority():
    def m(scale, v):
        return dict(modules=np.array(["W1"]), ep_mod=np.array([scale]), hist_mod=np.array([[v]]))
    mods = [m(1.0, 1), m(1.0, 2), m(2.0, 4)]
    with pytest.raises(fc.ProvenanceError):
        fc.sum_mods(mods)
    fc.AXIS_MAJORITY = True
    try:
        assert fc.sum_mods(mods)["hist_mod"][0, 0] == 3
        with pytest.raises(fc.ProvenanceError):          # two groups of equal size: no majority
            fc.sum_mods(mods[1:])
    finally:
        fc.AXIS_MAJORITY = False
