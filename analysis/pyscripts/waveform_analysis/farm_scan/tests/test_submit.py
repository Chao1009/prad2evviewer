"""Tests of the farm_scan run lists, config check and workflow generator (slice 1).  Run: pytest farm_scan/tests/test_submit.py"""
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "submit"))
sys.path.insert(0, str(FS / "runlists"))
import make_runlists as mr   # noqa: E402
import make_workflow as mw   # noqa: E402

CFG = mw.load_config()


def runs_of(name):
    return mw.read_runlist(FS / "runlists" / name)


def test_runlist_counts():
    assert len(runs_of("good_runs_2p24GeV_H2_20261219.txt")) == 56
    assert len(runs_of("good_runs_0p73GeV_H2_20261219.txt")) == 23
    assert len(runs_of("empty_0p73.txt")) == 6
    assert len(runs_of("empty_2p24.txt")) == 0
    assert len(runs_of("h2_3p49.txt")) == 112
    assert len(runs_of("empty_3p49.txt")) == 37
    assert sum(1 for line in (FS / "runlists/good_runs_0p73GeV_H2_20261219.txt").read_text().splitlines() if line.endswith("strict")) == 18
    for f in (FS / "runlists").glob("*.txt"):
        assert 24937 not in mw.read_runlist(f)
        head = f.read_text().splitlines()[:9]
        assert all(any(h.startswith(k) for h in head) for k in ("# source:", "# date:", "# rule:", "# rt:", "# sha256:"))


def test_skip_tags():
    assert len(mw.read_runlist(FS / "runlists/h2_3p49.txt", ["old_window"])) == 89
    assert all(r > 24512 for r in mw.read_runlist(FS / "runlists/h2_3p49.txt", ["old_window"]))


@pytest.mark.skipif(not (shutil.which("soffice") and mr.DATA.exists()), reason="needs soffice and the xls files")
def test_runlists_regenerate(tmp_path):
    assert mr.main(["--out-dir", str(tmp_path), "--date", "20261219"]) == 0
    for f in tmp_path.glob("*.txt"):
        assert mw.read_runlist(f) == runs_of(f.name)


def test_splits_for():
    s = mw.splits_for(700, 10)
    assert len(s) == 10 and s[0] == 0 and {b - a for a, b in zip(s, s[1:])} == {70}
    assert mw.splits_for(7, 10) == list(range(7))


def test_check_config_refuses():
    p = subprocess.run(["bash", "-c", f'source {FS}/farm_config.sh; fs_check_config'], capture_output=True, text=True)
    assert p.returncode != 0 and "FS_ACCOUNT" in p.stderr and "FS_PY_SETUP" in p.stderr
    assert mw.main(["--rt", "2p24GeV_H2", "--out-dir", "/nonexistent/never"]) == 2


def test_dry_run(tmp_path, capsys):
    rl = tmp_path / "rl.txt"
    rl.write_text("# fake\n25205\n25211\n25213\n")
    lst = tmp_path / "listing.txt"
    lst.write_text("".join(f"prad_0{r}.evio.{i:05d}\n" for r in (25205, 25211, 25213) for i in range(200)))
    assert mw.main(["--dry-run", "--rt", "2p24GeV_H2", "--runlist", str(rl), "--listing-file", str(lst), "--out-dir", str(tmp_path / "g")]) == 0
    jobs = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith("swif2 add-job")]
    assert len(jobs) == 3 and all(ln.count("-input ") == 10 for ln in jobs)
    assert "-input prad_025205.evio.00020 mss:/mss/clas12/rg-o/data/prad_025205/prad_025205.evio.00020" in jobs[0]
    assert "farm_job.sh --rt 2p24GeV_H2 --run 25205 --splits 0,20,40" in jobs[0]


def test_stage2_dry_run(tmp_path, capsys):
    assert mw.main(["--dry-run", "--stage", "2", "--rt", "2p24GeV_H2", "--out-dir", str(tmp_path)]) == 0
    jobs = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith("swif2 add-job")]
    assert len(jobs) == 12 and "farm_stage2.sh --rt 2p24GeV_H2 --chunk 0 --runs 25205" in jobs[0]
