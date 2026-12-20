"""Tests of job/red_energy.py and job/stage2_report.py (pytest): synthetic degenerate reports (fast) and the reducer on the local ep report
(slow: skipped when output/cluster_time/ep_report is absent or BM cannot be imported, i.e. prad2py is missing)."""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "job"))
import fs_io  # noqa: E402
import red_energy as R  # noqa: E402
import stage2_report as S2  # noqa: E402

EP = fs_io.PYS / "output" / "cluster_time" / "ep_report" / "0p73GeV_H2"


@pytest.fixture(scope="module")
def bm():
    try:
        return R._bm()
    except Exception as exc:          # noqa: BLE001  prad2py or the database missing
        pytest.skip(f"energy_resolution_benchmark not importable: {exc!r}")


def _check_mod(mod):
    n = len(fs_io.pbwo4_modules())
    assert mod["modules"].shape == (n,)
    for k in ("hist_mod", "hist_mod_oos"):
        assert mod[k].shape[0] == n
    assert mod["n_pool_mod"].shape == (n,)


def test_missing_report_gives_no_ep(tmp_path, bm):
    mod, rows = R.energy_reduce(tmp_path / "nothing", None, "0p73GeV_H2")
    _check_mod(mod)
    assert int(mod["n_pool"]) == 0
    assert rows and all(r["status"] == "no_ep" for r in rows)


def _fake_report(d, n_cl, run=24590):
    """splits.tsv / regions_splits.tsv / thr_clusters.npz with n_cl pool clusters on PbWO4 seeds of one split."""
    import json as js
    import os
    mp = js.loads((Path(os.environ["PRAD2_DATABASE_DIR"]) / "hycal_map.json").read_text())
    seeds = np.array([i for i, m in enumerate(mp) if m["t"] == "PbWO4" and (m["geo"]["x"] ** 2 + m["geo"]["y"] ** 2) < 200 ** 2][:20])
    rng = np.random.default_rng(1)
    s = rng.choice(seeds, n_cl)
    e = rng.normal(700, 30, n_cl)
    d.mkdir(parents=True)
    np.savez(d / "thr_clusters.npz", hz=6265.9, ebeam=728.9, run=np.full(n_cl, run), split=np.full(n_cl, 10), seed=s, e=e, e_oos=e,
             used=np.ones(n_cl, bool), used_oos=np.ones(n_cl, bool), ref=np.full(n_cl, 726.7), ref_oos=np.full(n_cl, 726.7))
    cols = ["run_type", "run", "split", "path", "variant", "n_pool", "n_used", "eprime", "res_cb", "res_g2", "mu_ep", "res_cb_oos",
            "res_g2_oos", "mu_ep_oos", "yield_n", "yield_legacy_n"]
    row = ["0p73GeV_H2", run, 10, "g20", "all", n_cl, n_cl, 726.7, 3.1, 3.6, 0.3, 3.2, 3.7, 0.3, n_cl, n_cl]
    (d / "splits.tsv").write_text("\t".join(cols) + "\n" + "\t".join(map(str, row)) + "\n")
    rc = ["run_type", "run", "split", "path", "kind", "region", "n", "n_range", "sep_pi", "sep_pi_oos"]
    (d / "regions_splits.tsv").write_text("# overrides: none\n" + "\t".join(rc) + "\n" +
                                          "\t".join(map(str, ["0p73GeV_H2", run, 10, "g20", "ep", "pool", n_cl, n_cl, 6.2, 6.3])) + "\n")


def test_sparse_and_empty_labels(tmp_path, bm):
    d = tmp_path / "0p73GeV_H2"
    _fake_report(d, 300)
    mod, rows = R.energy_reduce(d, None, "0p73GeV_H2")
    _check_mod(mod)
    run_row = [r for r in rows if r["kind"] == "run"][0]
    assert run_row["status"] == "sparse" and run_row["n_splits"] == 1 and run_row["run"] == 24590
    assert mod["hist_mod"].sum() + mod["under_mod"].sum() + mod["over_mod"].sum() == 300 == int(mod["n_pool"])
    assert all(r["status"] == "sparse" for r in rows if r["kind"] != "module")
    mod2, rows2 = R.energy_reduce(d, None, "empty_0p73")                 # empty-target run type: always no_ep
    assert {r["status"] for r in rows2} == {"no_ep"}
    _check_mod(mod2)
    _, rows3 = R.energy_reduce(d, 99999, "0p73GeV_H2")                   # run absent from the report
    assert [r["status"] for r in rows3] == ["no_ep"]


def test_stage2_reentrant(tmp_path):
    out = tmp_path / "o" / "0p73GeV_H2" / "report_1"
    out.mkdir(parents=True)
    (out / "manifest.json").write_text("{}")
    assert S2.stage2("0p73GeV_H2", "1", [24590], tmp_path / "o", tmp_path / "w") == out
    assert not (tmp_path / "w").exists()


def test_stage2_missing_inputs(tmp_path, bm):
    out = S2.stage2("empty_0p73", "7", [1, 2], tmp_path / "o", tmp_path / "w")
    h, rows = fs_io.read_tsv(out / "energy_run.tsv")
    assert h["missing_runs"] == [1, 2] and rows and {r["status"] for r in rows} == {"no_ep"} and rows[0]["chunk"] == "7"
    assert json.loads((out / "manifest.json").read_text())["files"]["energy_mod.npz"]["size"] > 0
    hdr, mod = fs_io.load_npz(out / "energy_mod.npz")
    _check_mod(mod)


@pytest.mark.skipif(not (EP / "thr_clusters.npz").exists(), reason="local ep report absent")
def test_energy_reduce_local_report(bm):
    mod, rows = R.energy_reduce(EP, 24590, "0p73GeV_H2")
    _check_mod(mod)
    n = int(mod["n_pool"])
    assert n > 0
    assert mod["hist_mod"].sum() + mod["under_mod"].sum() + mod["over_mod"].sum() == n
    assert mod["hist_mod_oos"].sum() + mod["under_mod_oos"].sum() + mod["over_mod_oos"].sum() == n
    assert int(mod["n_pool_mod"].sum()) == n
    sp = [r for r in rows if r["kind"] == "split"]
    assert sum(r["n_pool"] for r in sp) == n
    run = [r for r in rows if r["kind"] == "run"][0]
    L = [r for r in csv.DictReader((x for x in open(EP / "splits.tsv") if not x.startswith("#")), delimiter="\t")
         if r["run"] == "24590" and r["path"] == "g20" and r["variant"] == "all"]
    m, se = bm.mean_se([float(r["res_cb_oos"]) for r in L])
    assert abs(run["res_cb_oos"] - m) < 1e-9 and abs(run["res_cb_oos_se"] - se) < 1e-9
    assert run["status"] == "ok" and math.isfinite(run["sep_pi_oos"])
    mods = [r for r in rows if r["kind"] == "module" and math.isfinite(r["mu_M"])]
    assert mods and all(r["sigma_M"] > 0 for r in mods)
