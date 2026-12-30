"""Tests of the v4 chain options (pytest): stage2_report.py --chain / --nonlin-table / --no-lms, fit_energy.py --chain, compare_farm_local.py v4.
Fast: no BM report is run (BM.report and stage 1 files are replaced or absent).  Run: cd analysis/pyscripts && source setup_env.sh && pytest waveform_analysis/farm_scan/tests/test_v4.py"""
import json
import os
import shutil
import sys
from pathlib import Path

import pytest

FS = Path(__file__).resolve().parent.parent
for sub in ("job", "local"):
    sys.path.insert(0, str(FS / sub))
import compare_farm_local as K  # noqa: E402
import fit_energy  # noqa: E402
import fs_common as fc  # noqa: E402
import fs_io  # noqa: E402
import red_energy as R  # noqa: E402
import stage2_report as S2  # noqa: E402

SRC = Path(os.environ.get("FS_TEST_OUT", FS / "out" / "mac_20261219"))
RT, RUN = "0p73GeV_H2", 24590


@pytest.fixture(scope="module")
def bm():
    try:
        return R._bm()
    except Exception as exc:          # noqa: BLE001  prad2py or the database missing
        pytest.skip(f"energy_resolution_benchmark not importable: {exc!r}")


def test_stage2_chain_option_and_ta_forced_v3(tmp_path, bm, capsys):
    """--chain defaults to v3 (report_<K>); v4 goes to report_<K>_v4 with the BM sets in the header; Ta stays v3 in report_<K>."""
    o, w = tmp_path / "o", tmp_path / "w"
    assert S2.stage2(RT, "1", [1], o, w).name == "report_1"
    out = S2.stage2(RT, "1", [1], o, w, chain="v4")
    h = fs_io.read_tsv(out / "energy_run.tsv")[0]
    assert out.name == "report_1_v4" and h["chain"] == h["chain_effective"] == "v4" and h["chain_sets"][0] == 'CHAIN="v4"'
    ta = S2.stage2("2p24GeV_Ta_X17", "1", [1], o, w, chain="v4")
    h = fs_io.read_tsv(ta / "energy_run.tsv")[0]
    assert ta.name == "report_1" and h["chain"] == "v4" and h["chain_effective"] == "v3" and h["chain_sets"] == [] and "Ta" in h["chain_note"]
    assert "always v3" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        S2.main(["--rt", RT, "--chunk", "1", "--runs", "1", "--out-root", str(o), "--work-root", str(w), "--chain", "v5"])


def test_stage2_nonlin_table_and_no_lms_option(tmp_path):
    """--nonlin-table is the NONLIN_TABLE literal; --no-lms drops LMS_CORR (2p24GeV_H2 only, and only when every run has an LMS file)."""
    assert S2.v4_sets(RT, [RUN], "t.json") == ['CHAIN="v4"', "NONLIN_TABLE='t.json'"]
    lms_dir = Path(R._bm().LMS_DIR) if os.environ.get("PRAD2_DATABASE_DIR") else None
    if lms_dir is None or not (lms_dir / "prad_025257_gain_corr.root").exists():
        pytest.skip("LMS gain-correction files absent")
    assert S2.v4_sets("2p24GeV_H2", [25257])[-1] == "LMS_CORR=True"
    assert "LMS_CORR=True" not in S2.v4_sets("2p24GeV_H2", [25257], lms=False)
    assert "LMS_CORR=True" not in S2.v4_sets("2p24GeV_H2", [25257, 1])


def test_stage2_lms_needs_uproot(tmp_path, monkeypatch):
    """LMS files present but no uproot in the venv: the job stops with a message instead of a report failing into no_ep rows."""
    (tmp_path / "prad_025257_gain_corr.root").write_bytes(b"")
    monkeypatch.setattr(R._bm(), "LMS_DIR", str(tmp_path))
    monkeypatch.setitem(sys.modules, "uproot", None)
    with pytest.raises(SystemExit, match="uproot"):
        S2.v4_sets("2p24GeV_H2", [25257])


def test_run_report_applies_and_restores_sets(tmp_path, bm, monkeypatch):
    seen = {}
    monkeypatch.setattr(bm, "report", lambda *a, **k: seen.update(chain=bm.CHAIN, nl=bm.NONLIN_TABLE, ov=bm.OVERRIDES))
    S2.run_report(tmp_path, tmp_path / "r", RT, [RUN], 1, ['CHAIN="v4"', "NONLIN_TABLE='nonlin_v4_20261219.json'"])
    assert seen == dict(chain="v4", nl="nonlin_v4_20261219.json", ov='CHAIN="v4" NONLIN_TABLE=\'nonlin_v4_20261219.json\'')
    assert (bm.CHAIN, bm.NONLIN_TABLE, bm.OVERRIDES) == ("v3", "", "none")


def test_run_report_ring_calib_off_by_default(tmp_path, bm, monkeypatch):
    """Stage 2 runs BM.report without the P7 ring calibration unless asked (ring rows only, pool rows identical); BM's table is restored."""
    seen, table = [], dict(bm.RING_CALIB_BY_RT)
    monkeypatch.setattr(bm, "report", lambda *a, **k: seen.append(dict(bm.RING_CALIB_BY_RT)))
    S2.run_report(tmp_path, tmp_path / "r", RT, [RUN], 1)
    S2.run_report(tmp_path, tmp_path / "r", RT, [RUN], 1, ring=True)
    assert seen == [{}, table] and table and bm.RING_CALIB_BY_RT == table


@pytest.mark.skipif(not (SRC / RT / f"run_{RUN}" / "manifest.json").exists(), reason="no fetched 24590 output")
def test_fit_energy_chain_option(tmp_path, monkeypatch):
    """fit_energy --chain v4 reads only the _v4 chunks (Ta the v3 ones), writes <kind>_v4 tables with a chain column; v3 default unchanged."""
    t = tmp_path / "tree"
    for rt in (RT, "2p24GeV_Ta_X17"):
        run = t / rt / f"run_{RUN}"
        shutil.copytree(SRC / RT / f"run_{RUN}", run)
        man = json.loads((run / "manifest.json").read_text())
        man["files"] = {k: v for k, v in man["files"].items() if k in ("energy_mod.npz", "energy_run.tsv")}
        for name in ("report_1", "report_1_v4"):
            rep = t / rt / name
            rep.mkdir()
            for fn in man["files"]:
                shutil.copy(run / fn, rep / fn)
            h, rows = fs_io.read_tsv(rep / "energy_run.tsv")
            fs_io.write_tsv(rep / "energy_run.tsv", h, [dict(r, chunk="1") for r in rows])
            (rep / "manifest.json").write_text(json.dumps(man))
    assert list(fc.RT(t, RT, quiet=True).chunks) == ["1"] and fc.RT(t, RT, quiet=True).chunks["1"].name == "report_1"
    r4, ta = fc.RT(t, RT, quiet=True, chain="v4"), fc.RT(t, "2p24GeV_Ta_X17", quiet=True, chain="v4")
    assert r4.chunks["1"].name == "report_1_v4" and ta.chunks["1"].name == "report_1" and ta.chain == "v3"
    assert {x["chain"] for x in fit_energy.table21_rows(r4)} == {"v3", "v4"} and {x["chain"] for x in fit_energy.table21_rows(ta)} == {"v3", "v3 (Ta)"}
    monkeypatch.setattr(sys, "argv", ["fit_energy.py", str(t), "--chain", "v4", "--out-dir", str(tmp_path / "p")])
    fit_energy.main()
    names = sorted(p.name for p in (tmp_path / "p").iterdir())
    assert any("_table21_v4_" in n for n in names) and any("_energy_module_v4_" in n for n in names) and not any("_table21_2" in n for n in names)
    assert fs_io.read_header(next((tmp_path / "p").glob("farm_scan_2p24GeV_Ta_X17_table21_v4_*.tsv")))["tag"].endswith("_v4")


V4_REF = K.V4_CACHE / "v4" / RT / "splits.tsv"


@pytest.mark.skipif(not (V4_REF.exists() and K.V4_TSV.exists()), reason="v4 BM report cache absent")
def test_compare_v4_mode_synthetic_chunk(tmp_path, bm):
    """v4 mode on a chunk built from the BM v4 splits.tsv itself: all PASS; one perturbed res_cb_oos: FAIL, exit 1; Ta chunk ignored."""
    gate = f"g{bm.CONTROL_GATE[RT]:g}"
    ref = [r for r in K.read_plain_tsv(V4_REF) if r["path"] == gate and r["variant"] == "all"]
    runs = sorted({int(r["run"]) for r in ref})
    d = tmp_path / "o" / RT / "report_0_v4"
    d.mkdir(parents=True)
    cols = ["chunk", "kind", "status", "run", "split", "path"] + list(K.SPLIT_Q) + ["eprime"] + list(K.SPLIT_EXACT)
    rows = [dict(chunk="0", kind="split", status="ok", **{c: r[c] for c in cols[3:]}) for r in ref]
    h = fs_io.make_header(None, RT, [], None, runs=runs, chain="v4", chain_effective="v4", chain_sets=['CHAIN="v4"'])
    fs_io.write_tsv(d / "energy_run.tsv", h, rows, cols)
    (d / "manifest.json").write_text("{}")
    shutil.copytree(d.parent, tmp_path / "o" / "2p24GeV_Ta_X17")           # a Ta chunk is skipped, not compared
    a = K.main(["v4", "--out-root", str(tmp_path / "o"), "--tsv", str(tmp_path / "v.tsv")])
    got = K.read_plain_tsv(tmp_path / "v.tsv")
    assert a == 0 and got and {g["rt"] for g in got} == {RT} and {g["pass"] for g in got} == {"PASS"}
    assert {"res_cb_oos_mean_vs_tsv", "mu_ep_oos_se_vs_tsv"} <= {g["quantity"] for g in got}
    rows[0]["res_cb_oos"] = float(rows[0]["res_cb_oos"]) + 1e-3
    fs_io.write_tsv(d / "energy_run.tsv", h, rows, cols)
    assert K.main(["v4", "--out-root", str(tmp_path / "o"), "--tsv", str(tmp_path / "v.tsv")]) == 1
