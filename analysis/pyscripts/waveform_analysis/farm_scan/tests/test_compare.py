"""Tests of local/compare_farm_local.py (pytest).  Needs a complete job directory of run 24590 (FS_TEST_OUT_ROOT, default the lead's Mac output
or the scratch copy); tests are skipped when it is absent.  Slow tests (-m slow) also read the local chain (PR.load of the 278 MB scan).
Run:  cd analysis/pyscripts && source setup_env.sh && pytest waveform_analysis/farm_scan/tests/test_compare.py [-m slow]
"""
import math
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "local"))
sys.path.insert(0, str(FS / "job"))
import compare_farm_local as K                          # noqa: E402
import fs_io                                            # noqa: E402

RT, RUN = "0p73GeV_H2", 24590
SCRATCH = Path("/private/tmp/claude-505/-Users-L00338853-work-PRad-prad2evviewer-analysis-pyscripts-waveform-analysis/"
               "ed70d4d9-94f2-4cde-b9a0-fcae32770aa9/scratchpad")
ROOTS = [Path(os.environ["FS_TEST_OUT_ROOT"])] if "FS_TEST_OUT_ROOT" in os.environ else [K.DEFAULT_OUT, SCRATCH / "sup-2d30d3-out"]
ROOT = next((r for r in ROOTS if (r / RT / f"run_{RUN}" / "manifest.json").exists()), None)
needs_job = pytest.mark.skipif(ROOT is None, reason="job output of run 24590 absent")


def test_rec_pass_fail_info():
    rows = []
    assert K.rec(rows, 1, "x", "q", "s", 1.0, 1.0 + 5e-7, 1e-6)
    assert not K.rec(rows, 1, "x", "q", "s", 1.0, 1.1, 1e-6)
    assert K.rec(rows, 1, "x", "q", "s", float("nan"), float("nan"), 0)
    assert not K.rec(rows, 1, "x", "q", "s", 1.0, float("nan"), 0)
    assert K.rec(rows, 1, "x", "q", "s", 1.0, 2.0, 0, info=True)
    assert [r["pass"] for r in rows] == ["PASS", "FAIL", "PASS", "FAIL", "INFO"]
    assert math.isclose(rows[1]["diff"], -0.1)


def test_stride_tolerance_and_summary(capsys):
    assert K.se2(0.3, 0.4) == pytest.approx(1.0) and math.isnan(K.se2(float("nan"), 1.0))
    rows = []
    K.rec(rows, 1, "x", "a", "s", 1, 1, 0)
    K.rec(rows, 1, "x", "b", "s", 1, 2, 0)
    assert not K.summarize(rows)
    out = capsys.readouterr().out
    assert "PASS  run 1" in out and "FAIL  run 1" in out


@needs_job
def test_farm_mode_self_and_perturbed(tmp_path, capsys):
    args = ["farm", "--farm", str(ROOT), "--mac", str(ROOT), "--rt", RT, "--run", str(RUN)]
    assert K.main(args) == 0
    d = tmp_path / RT / f"run_{RUN}"
    shutil.copytree(ROOT / RT / f"run_{RUN}", d)
    h, a = fs_io.load_npz(d / "pileup_mod.npz")
    a["n_cut"][5] += 1
    fs_io.save_npz(d / "pileup_mod.npz", h, **a)
    assert K.main(["farm", "--farm", str(tmp_path), "--mac", str(ROOT), "--rt", RT, "--run", str(RUN)]) == 1
    assert "FAIL pileup_mod:n_cut" in capsys.readouterr().out


@needs_job
def test_farm_mode_res_cb_perturbed(tmp_path):
    d = tmp_path / RT / f"run_{RUN}"
    shutil.copytree(ROOT / RT / f"run_{RUN}", d)
    t = (d / "energy_run.tsv").read_text().split("\n")
    i = next(j for j, ln in enumerate(t) if ln.startswith("split\t"))
    cols = t[1].split("\t")
    f = t[i].split("\t")
    f[cols.index("res_cb")] = str(float(f[cols.index("res_cb")]) + 1e-3)
    t[i] = "\t".join(f)
    (d / "energy_run.tsv").write_text("\n".join(t))
    assert K.main(["farm", "--farm", str(tmp_path), "--mac", str(ROOT), "--rt", RT, "--run", str(RUN)]) == 1


@needs_job
def test_load_job_and_energy_exotic_time(tmp_path):
    job = K.load_job(ROOT / RT / f"run_{RUN}")
    assert job["splits"] == [10, 60] and len(job["events"]) == 2
    rows = []
    K.check_energy(job, rows)
    assert any(r["quantity"] == "res_cb_oos_mean_stride" for r in rows)
    assert all(r["pass"] == "INFO" for r in rows if r["scope"].startswith("split"))        # N_s subset: per-split rows are informational
    rows = []
    K.check_exotic(job, rows, None)
    assert rows and all(r["pass"] in ("PASS", "INFO") for r in rows), [r for r in rows if r["pass"] == "FAIL"]
    rows = []
    K.check_time(job, rows)
    assert any(r["quantity"].startswith("time_all") for r in rows)


@pytest.mark.slow
@needs_job
def test_pileup_stride_runs():
    job = K.load_job(ROOT / RT / f"run_{RUN}")
    rows = []
    K.check_pileup(job, rows)
    assert len(rows) == 2 and all(math.isfinite(r["local"]) for r in rows)


def test_wilson_matches_p4():
    p4 = K._p4()
    lo, hi = p4.wilson(5, 1000)
    assert lo < 0.005 < hi


@needs_job
def test_reference_make_check_and_perturbed(tmp_path):
    ref = tmp_path / "ref"
    assert K.main(["reference", "--make", str(ROOT), RT, str(RUN), "--ref-dir", str(ref)]) == 0
    assert (ref / "mod_digest.tsv").exists() and sum(f.stat().st_size for f in ref.iterdir()) < 1_000_000
    assert K.main(["reference", "--check", str(ROOT), RT, str(RUN), "--ref-dir", str(ref)]) == 0
    d = tmp_path / "tree" / RT / f"run_{RUN}"
    shutil.copytree(ROOT / RT / f"run_{RUN}", d)
    h, a = fs_io.load_npz(d / "pileup_mod.npz")
    a["n_cut"][5] += 1
    fs_io.save_npz(d / "pileup_mod.npz", h, **a)
    assert K.main(["reference", "--check", str(tmp_path / "tree"), RT, str(RUN), "--ref-dir", str(ref)]) == 1
    assert K.main(["reference", "--check", str(tmp_path / "tree"), RT, str(RUN), "--ref-dir", str(ref), "--platform"]) == 1   # counters stay exact


def test_platform_tolerance_rule():
    assert K.is_fit_hist("energy_mod.npz", "hist_mod") and K.is_fit_hist("pileup_mod.npz", "core_h_chi2")
    assert not K.is_fit_hist("pileup_mod.npz", "n_cut") and not K.is_fit_hist("time_mod.npz", "hist_all")
    assert K.l1_limit(100) == 4 and abs(K.l1_limit(1e6) - 1000) < 1e-9
    assert not K._cell_ok("sigma_M", "24.3094", "24.3078")[0]                      # strict: rel 6.4e-5 > 1e-6
    assert K._cell_ok("sigma_M", "24.3094", "24.3078", platform=True)[0]           # platform: rel 6.4e-5 <= 1e-3
    assert not K._cell_ok("sigma_M", "24.3094", "24.4", platform=True)[0]          # rel 3.7e-3
    assert not K._cell_ok("n_pool", "100", "101", platform=True)[0]                # integer cells stay exact
