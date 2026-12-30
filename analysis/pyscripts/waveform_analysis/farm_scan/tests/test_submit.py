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
    gem = [24798, 24799, 24801, 24805, 24806, 24807, 24812]
    both = mw.read_runlist(FS / "runlists/h2_3p49.txt", ["old_window", "gem_only"])
    assert len(both) == 82 and not set(gem) & set(both) and set(gem) <= set(mw.read_runlist(FS / "runlists/h2_3p49.txt", ["old_window"]))
    assert CFG["FS_SKIP_TAGS"].split() == ["old_window", "gem_only"]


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
    assert p.returncode != 0 and "FS_VOLATILE" in p.stderr and "FS_ACCOUNT" not in p.stderr and "FS_PY_SETUP" not in p.stderr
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
    assert all("-stdout /dev/null -stderr /dev/null" in ln and "/volatile" not in ln.split(" bash ")[0] for ln in jobs)


def test_stage2_dry_run(tmp_path, capsys):
    assert mw.main(["--dry-run", "--stage", "2", "--rt", "2p24GeV_H2", "--out-dir", str(tmp_path)]) == 0
    jobs = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith("swif2 add-job")]
    k = int(CFG["FS_STAGE2_CHUNK"])
    assert len(jobs) == -(-56 // k) and "farm_stage2.sh --rt 2p24GeV_H2 --chunk 0 --runs 25205" in jobs[0]
    assert all("-stdout /dev/null -stderr /dev/null" in ln and "/volatile" not in ln.split(" bash ")[0] for ln in jobs)
    assert not any("--chain" in ln or "_v4" in ln for ln in jobs)
    assert (tmp_path / f"swif2_report_2p24GeV_H2_{CFG['FS_TAG']}.sh").exists()


def test_stage2_v4_dry_run(tmp_path, capsys):
    tag = CFG["FS_TAG"]
    assert mw.main(["--dry-run", "--stage", "2", "--chain", "v4", "--rt", "2p24GeV_H2", "--out-dir", str(tmp_path)]) == 0
    lines = capsys.readouterr().out.splitlines()
    jobs = [ln for ln in lines if ln.startswith("swif2 add-job")]
    k = int(CFG["FS_STAGE2_CHUNK"])
    assert len(jobs) == -(-56 // k)
    assert all(f"-workflow farm_report_2p24GeV_H2_v4_{tag} " in ln and ln.endswith(" --chain v4") for ln in jobs)
    assert "-name fr_2p24GeV_H2_0_v4 " in jobs[0] and "farm_stage2.sh --rt 2p24GeV_H2 --chunk 0 --runs 25205" in jobs[0]
    assert lines[-1] == f"swif2 run -workflow farm_report_2p24GeV_H2_v4_{tag}"
    assert (tmp_path / f"swif2_report_2p24GeV_H2_v4_{tag}.sh").exists() and (tmp_path / f"jobs_report_2p24GeV_H2_v4_{tag}.tsv").exists()
    assert not (tmp_path / f"swif2_report_2p24GeV_H2_{tag}.sh").exists()
    with pytest.raises(SystemExit):
        mw.main(["--dry-run", "--chain", "v4", "--rt", "2p24GeV_H2", "--out-dir", str(tmp_path)])        # stage 1 is always v3


def test_stage2_no_single_run_tail(tmp_path, capsys, monkeypatch):
    rl, _ = _fake_listing(tmp_path)                                    # 3 runs, chunk 2 -> one chunk of 3 (no 1-run chunk without ring calibration)
    monkeypatch.setattr(mw, "load_config", lambda: dict(CFG, FS_STAGE2_CHUNK="2"))
    assert mw.main(["--dry-run", "--stage", "2", "--rt", "2p24GeV_H2", "--runlist", str(rl), "--out-dir", str(tmp_path / "g")]) == 0
    jobs = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith("swif2 add-job")]
    assert len(jobs) == 1 and "--runs 25205,25211,25213" in jobs[0]


def _fake_listing(tmp_path, runs=(25205, 25211, 25213)):
    rl = tmp_path / "rl.txt"
    rl.write_text("# fake\n" + "".join(f"{r}\n" for r in runs))
    lst = tmp_path / "listing.txt"
    lst.write_text("".join(f"prad_0{r}.evio.{i:05d}\n" for r in runs for i in range(200)))
    return rl, lst


def test_workers_pass_through(tmp_path, capsys):
    rl, lst = _fake_listing(tmp_path)
    assert mw.main(["--dry-run", "--rt", "2p24GeV_H2", "--runlist", str(rl), "--listing-file", str(lst), "--out-dir", str(tmp_path / "g")]) == 0
    lines = capsys.readouterr().out.splitlines()
    jobs = [ln for ln in lines if ln.startswith("swif2 add-job")]
    assert len(jobs) == 3 and all(" -cores 4 " in ln and ln.endswith("--workers 4") for ln in jobs)
    assert f"swif2 run -workflow farm_scan_2p24GeV_H2_{CFG['FS_TAG']} -maxconcurrent 40" in lines
    assert mw.main(["--dry-run", "--stage", "2", "--rt", "2p24GeV_H2", "--out-dir", str(tmp_path / "g2")]) == 0
    jobs2 = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith("swif2 add-job")]
    assert jobs2 and all(" -cores 1 " in ln for ln in jobs2)
    cfg = dict(CFG, FS_CORES="2", FS_MAX_CONCURRENT="")
    script = mw.stage1_script(cfg, "2p24GeV_H2", [(25205, [0, 20])], "rl.txt", "")
    add = [ln for ln in script.splitlines() if ln.startswith("swif2 add-job")][0]
    assert " -cores 2 " in add and add.endswith("--workers 2")
    assert script.splitlines()[-1] == f"swif2 run -workflow farm_scan_2p24GeV_H2_{CFG['FS_TAG']}"


def test_resource_derivation():
    p = subprocess.run(["bash", "-c", f'source {FS}/farm_config.sh; fs_ram_mb 1; fs_ram_mb 4; echo $FS_RAM_2p24GeV_H2 $FS_TIME_3p49GeV_H2 $FS_DISK_0p73GeV_H2'],
                       capture_output=True, text=True, check=True)
    assert p.stdout.split("\n")[:3] == ["10500", "13000", "13000MB 5h 30GB"]
    ram = int(subprocess.run(["bash", "-c", f'source {FS}/farm_config.sh; fs_ram_mb'], capture_output=True, text=True, check=True).stdout)
    for rt in CFG["FS_RUN_TYPES"].split():
        assert CFG[f"FS_RAM_{rt}"] == f"{ram}MB"


def test_fetch_outputs(tmp_path):
    (tmp_path / "submit").mkdir()
    shutil.copy(FS / "submit/fetch_outputs.sh", tmp_path / "submit/fetch_outputs.sh")
    cfg = (FS / "farm_config.sh").read_text().replace('FS_VOLATILE="SET_ME"', 'FS_VOLATILE="/volatile/x"')
    (tmp_path / "farm_config.sh").write_text(cfg)
    p = subprocess.run(["bash", str(tmp_path / "submit/fetch_outputs.sh")], capture_output=True, text=True, check=True)
    lines = p.stdout.splitlines()
    assert len(lines) == 2 and lines[0].startswith("rsync -avPn ")
    assert lines[1] == (f"rsync -avP --exclude='*.part' -e \"ssh -J jyzhou@login.jlab.org\" jyzhou@ifarm:/volatile/x/{CFG['FS_TAG']}/out/ "
                        f"{tmp_path}/out/{CFG['FS_TAG']}/")


def test_swif_log_option(tmp_path):
    assert mw.swif_log_opts(dict(CFG, FS_SWIF_LOG="")) == ""
    assert mw.swif_log_opts(dict(CFG, FS_SWIF_LOG="/farm_out/u/@job_name@-@attempt_id@")).startswith(" -stdout /farm_out/u/")
    with pytest.raises(SystemExit):
        mw.swif_log_opts(dict(CFG, FS_SWIF_LOG="/volatile/x"))
