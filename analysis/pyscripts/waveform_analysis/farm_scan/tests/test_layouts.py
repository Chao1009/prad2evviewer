"""Tests of the stage-2 layouts: make_workflow --chunk-runs names and resources, fs_common layout filtering, stage2_layout_compare.  Run: pytest farm_scan/tests/test_layouts.py"""
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "submit"))
sys.path.insert(0, str(FS / "local"))
sys.path.insert(0, str(FS / "job"))
import make_workflow as mw   # noqa: E402

CFG = mw.load_config()
RT = "2p24GeV_H2"


def _jobs(capsys):
    return [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith("swif2 add-job")]


@pytest.mark.parametrize("arg,lay,n_jobs", [("2", "c2", 28), ("8", "c8", 7), ("all", "cAll", 1), ("0", "cAll", 1)])
def test_chunk_runs_names(tmp_path, capsys, arg, lay, n_jobs):
    tag = CFG["FS_TAG"]
    assert mw.main(["--dry-run", "--stage", "2", "--chunk-runs", arg, "--rt", RT, "--out-dir", str(tmp_path)]) == 0
    out = capsys.readouterr().out
    jobs = [ln for ln in out.splitlines() if ln.startswith("swif2 add-job")]
    assert len(jobs) == n_jobs
    assert all(f"-workflow farm_report_{RT}_{lay}_{tag} " in ln for ln in jobs)
    assert f"-name fr_{RT}_{lay}_0 " in jobs[0] and f"farm_stage2.sh --rt {RT} --chunk {lay}_0 --runs 25205" in jobs[0]
    assert (tmp_path / f"swif2_report_{RT}_{lay}_{tag}.sh").exists() and (tmp_path / f"jobs_report_{RT}_{lay}_{tag}.tsv").exists()
    assert sum(len(ln.split("--runs ")[1].split()[0].split(",")) for ln in jobs) == 56


def test_chunk_runs_v4_and_resources(tmp_path, capsys):
    tag = CFG["FS_TAG"]
    assert mw.main(["--dry-run", "--stage", "2", "--chunk-runs", "8", "--chain", "v4", "--rt", RT, "--out-dir", str(tmp_path)]) == 0
    jobs = _jobs(capsys)
    assert all(f"-workflow farm_report_{RT}_c8_v4_{tag} " in ln and ln.endswith(" --chain v4") for ln in jobs)
    assert f"-name fr_{RT}_c8_0_v4 " in jobs[0] and f"--chunk c8_0 " in jobs[0]
    ram, time = mw.stage2_resources(8)
    assert f"-ram {ram} " in jobs[0] and f"-time {time} " in jobs[0] and (ram, time) == ("10350MB", "4h")
    assert mw.stage2_resources(2) == ("8000MB", "3h")
    assert mw.stage2_resources(56) == ("53550MB", "12h") and mw.stage2_resources(82) == ("64000MB", "12h")


def test_default_layout_unchanged(tmp_path, capsys):
    assert mw.main(["--dry-run", "--stage", "2", "--rt", RT, "--out-dir", str(tmp_path)]) == 0
    jobs = _jobs(capsys)
    assert all(f"-ram {CFG['FS_RAM_STAGE2']} " in ln and "_c" not in ln.split(" bash ")[0].split("-name ")[1] for ln in jobs)
    assert f"farm_stage2.sh --rt {RT} --chunk 0 " in jobs[0]


def test_chunk_runs_stage1_refused(tmp_path):
    with pytest.raises(SystemExit):
        mw.main(["--dry-run", "--chunk-runs", "2", "--rt", RT, "--out-dir", str(tmp_path)])
    with pytest.raises(SystemExit):
        mw.main(["--dry-run", "--stage", "2", "--chunk-runs", "x", "--rt", RT, "--out-dir", str(tmp_path)])


def test_stage2_chunks_tail():
    assert mw.stage2_chunks(list(range(5)), 2) == [[0, 1], [2, 3, 4]]
    assert mw.stage2_chunks(list(range(9)), 8) == [list(range(9))]
    assert mw.stage2_chunks(list(range(5)), 0) == [list(range(5))]
    assert mw.stage2_chunks([], 0) == []


def test_layout_of_and_header_layout():
    import stage2_report as S2
    assert S2.layout_of("c2_3") == "c2" and S2.layout_of("cAll_0") == "cAll" and S2.layout_of("3") == "" and S2.layout_of("c8") == ""


def test_stage2_log_name_has_layout_and_chain():
    txt = (FS / "job/farm_stage2.sh").read_text()
    assert 'fs_log_attach "fr_${RT}_${CHUNK}${SFX}"' in txt and txt.index("SFX=") < txt.index("fs_log_attach")


# ---- fs_common layout filtering and the comparison tool on a minimal synthetic tree ----

HEAD = '# fs_header {"git_hash": "abc", "runlist_sha256": "x"}\n'
COLS = ["kind", "run", "split", "path", "status", "n_pool", "res_cb_oos", "res_cb", "res_g2_oos", "res_g2", "mu_ep_oos", "sep_pi_oos", "yield_pct"]


def _write(d: Path, rows, chunk=None):
    d.mkdir(parents=True)
    cols = (["chunk"] if chunk is not None else []) + COLS
    lines = [HEAD, "\t".join(cols) + "\n"]
    for r in rows:
        lines.append("\t".join(str(({"chunk": chunk, **r}).get(c, "")) for c in cols) + "\n")
    (d / "energy_run.tsv").write_text("".join(lines))
    (d / "manifest.json").write_text(json.dumps(dict(header=dict(git_hash="abc", runlist_sha256="x"), files={"energy_run.tsv": {}})))


def _rows(run, shift):
    rows = [dict(kind="split", run=run, split=s, path="g1", status="ok", n_pool=100, res_cb_oos=1.5 + shift + 0.01 * s, res_cb=1.4 + shift, res_g2_oos=1.5, res_g2=1.4,
                 mu_ep_oos=0.1, sep_pi_oos=2.0, yield_pct=90.0) for s in range(4)]
    return rows + [dict(kind="run", run=run, status="ok", n_pool=400, res_cb_oos=1.5 + shift, res_cb=1.4 + shift)]


@pytest.fixture
def tree(tmp_path):
    t = tmp_path / "out"
    for run in (1, 2):
        _write(t / RT / f"run_{run}", _rows(run, 0.0))
    _write(t / RT / "report_c2_0", _rows(1, -0.02) + _rows(2, -0.02), "c2_0")
    _write(t / RT / "report_c8_0", _rows(1, -0.03) + _rows(2, -0.03), "c8_0")
    _write(t / RT / "report_cAll_0", _rows(1, -0.03) + _rows(2, -0.03), "cAll_0")
    _write(t / RT / "report_0", _rows(1, 9.0) + _rows(2, 9.0), "0")                     # default-layout chunk: must not leak into a layout
    return t


def test_fs_common_layout_filter(tree):
    import fs_common as fc
    assert fc.layouts(tree, RT) == ["", "c2", "c8", "cAll"]
    assert list(fc.RT(tree, RT, quiet=True).chunks) == ["0"]
    assert list(fc.RT(tree, RT, quiet=True, layout="c8").chunks) == ["c8_0"]
    assert fc.RT(tree, RT, quiet=True, layout="cAll").chunks["cAll_0"].name == "report_cAll_0"
    assert fc.RT(tree, RT, quiet=True, chain="v4", layout="c2").chunks == {}


def test_layout_compare(tree, tmp_path):
    import stage2_layout_compare as LC
    rows = LC.compare(tree, RT, ["c2", "c8", "cAll"], quiet=True)
    rt = {r["layout"]: r for r in rows if r["kind"] == "rt"}
    assert set(rt) == {"job", "c2", "c8", "cAll"} and rt["c8"]["n_splits"] == 8
    assert math.isclose(rt["c2"]["res_cb_oos"], 1.5 - 0.02 + 0.015, abs_tol=1e-9)
    pair = {(r["layout"], r["other"]): r for r in rows if r["kind"] == "pair"}
    assert set(pair) == {("c2", "job"), ("c8", "job"), ("cAll", "job"), ("c2", "c8"), ("c2", "cAll"), ("c8", "cAll")}
    assert pair[("c2", "job")]["n_pairs"] == 8 and math.isclose(pair[("c2", "job")]["d_res_cb_oos"], -0.02, abs_tol=1e-9)
    assert math.isclose(pair[("c2", "c8")]["d_res_cb_oos"], 0.01, abs_tol=1e-9) and pair[("c8", "cAll")]["n_identical"] == 8
    assert math.isclose(pair[("c2", "c8")]["d_res_cb_oos_rt"], 0.01, abs_tol=1e-9) and pair[("c2", "c8")]["d_res_cb_oos_rt_se"] > 0
    assert sum(1 for r in rows if r["kind"] == "split") == 4 * 8
    od = tmp_path / "o"
    assert LC.main([str(tree), "--rt", RT, "--out-dir", str(od), "--date", "20260101"]) == 0
    md = (od / f"stage2_layouts_{RT}_20260101.md").read_text()
    assert "| c2 | job |" in md and "| cAll |" in md and (od / f"stage2_layouts_{RT}_20260101.tsv").read_text().startswith("# fs_header")
    assert LC.main([str(tree), "--rt", "none_rt", "--out-dir", str(od)]) == 1
