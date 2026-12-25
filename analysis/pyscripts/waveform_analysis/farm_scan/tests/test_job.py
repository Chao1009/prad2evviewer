"""Cheap tests of job/reduce_run.py: run-type mapping, evio names, manifest short-circuit and step re-entrancy with fakes (no scans)."""
import json
import sys
import types
from pathlib import Path

import numpy as np
import pytest

JOB = Path(__file__).resolve().parent.parent / "job"
sys.path.insert(0, str(JOB))
import reduce_run as rr  # noqa: E402


def test_rt_mapping():
    assert rr.analysis_rts("0p73GeV_H2") == ("0p73GeV_H2", "0p73GeV_H2")
    for e, h in (("0p73", "0p73GeV_H2"), ("2p24", "2p24GeV_H2"), ("3p49", "3p49GeV_H2")):
        assert rr.analysis_rts(f"empty_{e}") == (h, h)
    assert rr.analysis_rts("3p49GeV_H2_old") == ("3p49GeV_H2", "3p49GeV_H2_old")
    with pytest.raises(ValueError):
        rr.analysis_rts("2p24GeV_Ta_X17")


def test_parse_evio():
    assert rr.parse_evio("/x/prad_024590.evio.00010") == (24590, 10)
    with pytest.raises(ValueError):
        rr.parse_evio("/x/run_24590.evio")


def test_refuse_24937(tmp_path):
    with pytest.raises(SystemExit):
        rr.main(["--rt", "3p49GeV_H2", "--run", "24937", "--evio", "prad_024937.evio.00010", "--out-root", str(tmp_path), "--work-root", str(tmp_path)])


def test_merge_events_total():
    rows = rr.merge_events([{"split": 10, "n_seen": 5, "hist": [1, 2]}, {"split": 20, "n_seen": 7, "hist": [3, 4]}],
                           {"pr": {"10": 1.5, "20": 2.5}}, {"wall_bm_s": 9.0})
    assert [r["split"] for r in rows] == [10, 20, "total"]
    assert rows[-1]["n_seen"] == 12 and rows[-1]["hist"] == [4, 6] and rows[-1]["wall_bm_s"] == 9.0
    assert rows[0]["wall_pr_s"] == 1.5


@pytest.fixture
def fakes(tmp_path, monkeypatch):
    calls = []

    def fake_child(kind, run, art, out_final, evios, tmp, log):
        calls.append((kind, out_final.name))
        out_final.parent.mkdir(parents=True, exist_ok=True)
        np.savez(out_final, run=run, splits=np.array([rr.parse_evio(e)[1] for e in evios]))
        return True, 1.0

    def fake_rf(evio, rf_dir, log):
        calls.append(("rf", Path(evio).name))
        rf_dir.mkdir(parents=True, exist_ok=True)
        r, s = rr.parse_evio(evio)
        (rf_dir / f"{r:06d}_{s:05d}.npz").write_bytes(b"x")
        return True, 0.5

    def fake_report(bm_dir, root, rt, procs, log):
        calls.append(("report", rt))
        (root / rt).mkdir(parents=True, exist_ok=True)
        (root / rt / "thr_clusters.npz").write_bytes(b"x")
        return True

    monkeypatch.setattr(rr, "run_child", fake_child)
    monkeypatch.setattr(rr, "run_rf", fake_rf)
    monkeypatch.setattr(rr, "bm_report", fake_report)
    mod = np.array(["W1", "W2"])
    stub = lambda **k: types.SimpleNamespace(**k)       # noqa: E731
    monkeypatch.setitem(sys.modules, "red_pileup", stub(pileup_reduce=lambda m, run, rt: dict(
        mod=dict(modules=mod, n=np.ones(2)), events=[{"split": s, "n_seen": 1} for s in m], candidates=dict(x=np.zeros(1)))))
    monkeypatch.setitem(sys.modules, "red_energy", stub(energy_reduce=lambda d, run, rt: (dict(modules=mod), [{"status": "ok"}])))
    monkeypatch.setitem(sys.modules, "red_time", stub(time_reduce=lambda *a: (dict(modules=mod), [{"status": "ok"}])))
    return calls


def args(tmp_path):
    ev = [f"prad_024590.evio.{s:05d}" for s in (60, 10)]
    return ["--rt", "empty_0p73", "--run", "24590", "--evio", *ev, "--out-root", str(tmp_path / "o"), "--work-root", str(tmp_path / "w")]


def test_reentrancy(tmp_path, fakes, capsys):
    assert rr.main(args(tmp_path)) == 0
    out = tmp_path / "o" / "empty_0p73" / "run_24590"
    mf = json.loads((out / "manifest.json").read_text())
    assert mf["header"]["splits"] == [10, 60] and mf["header"]["analysis_rt"] == "0p73GeV_H2" and mf["header"]["rt"] == "empty_0p73"
    assert set(mf["files"]) >= {"pileup_mod.npz", "energy_run.tsv", "events.tsv"}
    assert (tmp_path / "w" / "empty_0p73" / "run_24590" / "bm" / "0p73GeV_H2" / "run_24590.npz").exists()
    assert (tmp_path / "w" / "empty_0p73" / "run_24590" / "pr" / "run_24590_s10.npz").exists()
    n = len(fakes)
    assert n == 2 + 2 + 2 + 1                           # 2 PR, 2 RF, 2 BM split scans (merged), report
    assert not list((tmp_path / "w" / "empty_0p73" / "run_24590" / "bm_parts").rglob("*.npz"))   # split files removed after the merge
    # manifest present: complete, nothing runs
    assert rr.main(args(tmp_path)) == 0 and len(fakes) == n and "complete" in capsys.readouterr().out
    # manifest removed: finished steps are skipped, reducers rerun
    (out / "manifest.json").unlink()
    assert rr.main(args(tmp_path)) == 0 and len(fakes) == n and (out / "manifest.json").exists()
    # a new split rescans only that split (and the BM scan, whose split set changed)
    a = args(tmp_path)
    a.insert(a.index("--evio") + 1, "prad_024590.evio.00030")
    (out / "manifest.json").unlink()
    assert rr.main(a) == 0
    assert [c for c in fakes[n:] if c[0] in ("pr", "rf")] == [("pr", "run_24590_s30.npz"), ("rf", "prad_024590.evio.00030")]
    assert sorted(c for c in fakes[n:] if c[0] == "bm") == [("bm", f"run_24590_s{s}.npz") for s in (10, 30, 60)]
    assert ("report", "0p73GeV_H2") in fakes[n:]         # a new BM scan invalidates the report


def test_run_type_patched_for_unlisted_run(tmp_path, fakes):
    """The parent's report and time reducer use BM.RUN_TYPE_OF (log weight per run type): an unlisted run must be patched in."""
    import energy_resolution_benchmark as BM
    a = [x.replace("24590", "25205") for x in args(tmp_path)]
    a[a.index("--rt") + 1] = "2p24GeV_H2"
    BM.RUN_TYPE_OF.pop(25205, None)
    assert rr.main(a) == 0 and BM.RUN_TYPE_OF[25205] == "2p24GeV_H2"
    BM.RUN_TYPE_OF.pop(25205, None)


def test_failed_split_no_manifest(tmp_path, fakes, monkeypatch):
    monkeypatch.setattr(rr, "run_child", lambda *a, **k: (False, 0.1))
    assert rr.main(args(tmp_path)) == 1
    assert not (tmp_path / "o" / "empty_0p73" / "run_24590" / "manifest.json").exists()


def test_bm_merge(tmp_path):
    """Per-split BM scan files -> the serial layout: sums, concatenation in split order, h_ev offset by the earlier splits' n_pass."""
    def part(split, n_pass, h_ev, e):
        p = tmp_path / f"run_1_s{split}.npz"
        np.savez(p, run=1, splits=np.array([split]), n_pass=n_pass, n_seen=n_pass + 1, wall_s=2.0, mod_n_bad=np.array([1, 0]),
                 mod_name=np.array(["W1", "W2"]), ev_number=np.arange(n_pass, dtype=np.int64), h_ev=np.array(h_ev, np.int32), h_e=np.array(e, np.float32))
        return p
    out = tmp_path / "bm" / "run_1.npz"
    rr.bm_merge([part(10, 3, [0, 2], [5.0, 6.0]), part(20, 2, [0, 1, 1], [7.0, 9.0, 8.0])], out, tmp_path / "tmp")
    with np.load(out) as z:
        assert z["splits"].tolist() == [10, 20] and int(z["n_pass"]) == 5 and int(z["n_seen"]) == 7 and float(z["wall_s"]) == 4.0
        assert z["h_ev"].tolist() == [0, 2, 3, 4, 4] and z["h_ev"].dtype == np.int32 and z["mod_n_bad"].tolist() == [2, 0]
        assert z["ev_number"].tolist() == [0, 1, 2, 0, 1] and z["mod_name"].tolist() == ["W1", "W2"] and int(z["run"]) == 1
    def hits(split, h_ev, extra):                       # a split without hits stores h_extra = [False] (energy_resolution_benchmark.scan)
        p = tmp_path / f"run_2_s{split}.npz"
        np.savez(p, splits=np.array([split]), n_pass=4, h_ev=np.array(h_ev, np.int32), h_extra=np.array(extra))
        return p
    rr.bm_merge([hits(1, [0, 0], [False, True]), hits(2, [], [False]), hits(3, [1], [False])], out, tmp_path / "tmp")
    with np.load(out) as z:
        assert z["h_ev"].tolist() == [0, 0, 9] and z["h_extra"].tolist() == [False, True, False]
    rr.bm_merge([hits(4, [], [False]), hits(5, [], [False])], out, tmp_path / "tmp")
    with np.load(out) as z:
        assert z["h_ev"].size == 0 and z["h_extra"].tolist() == [False]
    np.savez(tmp_path / "bad.npz", run=1, splits=np.array([30]), n_pass=1, other=np.zeros(1))
    with pytest.raises(KeyError):
        rr.bm_merge([tmp_path / "bad.npz"], out, tmp_path / "tmp")
