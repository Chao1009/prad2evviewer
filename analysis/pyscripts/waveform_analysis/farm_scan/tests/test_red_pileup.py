"""Tests of job/red_pileup.py (pytest).  Needs the PR exotic scans of 24590 split 10 (PILEUP_EXOTIC=1):
  quick  PILEUP_MAX_EVENTS=20000 scan  -> $FS_TEST_SCAN_DIR/quick/run_24590.npz   (fast tests)
  full   the whole split               -> $FS_TEST_SCAN_DIR/full/run_24590_s10.npz (slow: equality with the local chain's .p4.pkl)
Tests are skipped when the scan is absent.  Run:  cd analysis/pyscripts && source setup_env.sh && pytest waveform_analysis/farm_scan/tests/test_red_pileup.py [-m slow]
"""
import os
import pickle
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "job"))
import fs_io                                             # noqa: E402
import red_pileup as R                                   # noqa: E402

SCAN_DIR = Path(os.environ.get("FS_TEST_SCAN_DIR", "/private/tmp/claude-505/-Users-L00338853-work-PRad-prad2evviewer-analysis-pyscripts-waveform-analysis/"
                                "ed70d4d9-94f2-4cde-b9a0-fcae32770aa9/scratchpad/sup-2d30d3-wb"))
QUICK, FULL = SCAN_DIR / "quick" / "run_24590.npz", SCAN_DIR / "full" / "run_24590_s10.npz"
PKL = fs_io.PYS / "output" / "pileup_rates" / "exotic_full" / "run_24590_s10.p4.pkl"
RT = "0p73GeV_H2"
needs_quick = pytest.mark.skipif(not QUICK.exists(), reason="quick PR scan absent")
needs_full = pytest.mark.skipif(not (FULL.exists() and PKL.exists()), reason="full s10 scan or local p4.pkl absent")


@pytest.fixture(scope="module")
def quick():
    return R.pileup_reduce({10: QUICK}, 24590, RT)


@needs_quick
def test_keys_and_axes(quick):
    m, ev, c = quick["mod"], quick["events"], quick["candidates"]
    n = len(fs_io.pbwo4_modules())
    assert list(m["modules"]) == fs_io.pbwo4_modules()
    assert m["slice_edges"].size == R.NSL + 1 and m["slice_edges"][-1] == np.inf
    for q in R.MOD_KEYS:
        assert m[q].shape[0] == n, q
    assert m["k_counts"].shape == (n, R.KMAX + 1)
    assert all(m[q].shape == (n, R.NSL) for q in R.SL_KEYS)
    assert len(ev) == 1 and ev[0]["split"] == 10 and ev[0]["n_pass"] == int(m["n_pass"][0])
    assert c["ch_midx"].size == c["ch_k"].size == c["ch_split"].size and c["flag_key"].size == c["flag_cat"].size


@needs_quick
def test_counts_consistent(quick):
    m, ev = quick["mod"], quick["events"][0]
    assert int(m["n_kept"].sum()) == ev["n_kept"] > 0
    assert (m["k_counts"].sum(1) == m["n_kept"]).all()                                   # k-distribution sums to n_kept
    assert (m["k_counts"][:, 0] == 0).all()                                              # a kept channel has k >= 1
    assert (m["sl_cut"].sum(1) == m["n_cut"]).all()                                      # cut pile-up needs E_main >= 0.1 E_beam >= 10 MeV
    assert (m["sl_kept"].sum(1) <= m["n_kept"]).all()
    assert (m["sl_k2"] <= m["sl_kept"]).all() and (m["sl_nclip"] <= m["sl_kept"]).all()
    assert (m["n_keep_veto"] <= m["n_kept"]).all() and (m["n_cut"] <= m["n_big"]).all()
    excl = sum(m[f"f{i}"] for i in R.FLAGS)
    assert (sum(m[f"sl_f{i}"].sum(1) for i in R.FLAGS) <= excl).all()
    assert (m["b_ref_n"] <= 1).all() and (m["dead_splits"] <= 1).all() and int(m["dead_splits"].sum()) >= 0
    assert int(m["n_kept"].sum()) == ev["n_kept"] and ev["n_kept"] <= ev["n_kept_all_hycal"]


@needs_quick
def test_exclusive_counts_from_candidates(quick):
    c = quick["candidates"]
    cand = dict(db=c["ch_db"], tail=c["ch_tail"], w50=c["ch_w50"], k=c["ch_k"], nm=c["ch_nm"], c2s=c["ch_c2s"], c2k=c["ch_c2k"],
                nclip=c["ch_nclip"], trunc=c["ch_trunc"], s4=c["ch_s4"])
    cat = R.p4.flags_of(cand, R.p4.UNI)["cat"]
    n = len(fs_io.pbwo4_modules())
    for i in R.FLAGS:
        assert (np.bincount(c["ch_midx"][cat == i].astype(np.int64), minlength=n) == quick["mod"][f"f{i}"]).all()
    assert int((cat > 0).sum()) == c["flag_key"].size                                    # p7.row_categories flags the same rows


@needs_quick
def test_additive_over_splits(quick):
    two = R.pileup_reduce({10: QUICK, 20: QUICK}, 24590, RT)
    for q, v in quick["mod"].items():
        if q in ("modules", "slice_edges"):
            assert (two["mod"][q] == v).all()
        else:
            assert np.allclose(two["mod"][q], 2 * v), q
    assert [e["split"] for e in two["events"]] == [10, 20]
    assert two["candidates"]["ch_k"].size == 2 * quick["candidates"]["ch_k"].size


@needs_quick
def test_no_kept_channels(tmp_path):
    z = dict(np.load(QUICK))
    n = z["ch_k"].size
    z = {q: (v[:0] if q.startswith("ch_") and v.ndim and v.shape[0] == n else v) for q, v in z.items()}
    z["ev_n_kept"] = np.zeros_like(z["ev_n_kept"])
    fn = tmp_path / "run_24590.npz"
    np.savez_compressed(fn, **z)
    r = R.pileup_reduce({10: fn}, 24590, RT)
    assert int(r["mod"]["n_kept"].sum()) == 0 and r["candidates"]["ch_k"].size == 0 and r["events"][0]["n_kept"] == 0
    assert not list(tmp_path.glob(".prload_*"))                                           # temp dirs removed
    assert R.pileup_reduce({}, 24590, RT)["events"] == []


@pytest.mark.slow
@needs_full
def test_full_split_equals_local_chain():
    r = R.pileup_reduce({10: FULL}, 24590, RT)
    m = r["mod"]
    p = pickle.load(open(PKL, "rb"))                                                      # local per-split reduction (exotic_p4 --reduce)
    to_pw, _ = R._pw_axis(np.load(FULL))
    n = len(fs_io.pbwo4_modules())
    loc_n = np.zeros(n, np.int64)
    loc_n[to_pw[to_pw >= 0]] = p["n"][to_pw >= 0]
    assert (m["n_kept"] == loc_n).all()
    F = R.p4.flags_of(p["cand"], R.p4.UNI)
    cpidx = to_pw[p["cand"]["midx"].astype(np.int64)]
    for i in R.FLAGS:
        assert (m[f"f{i}"] == np.bincount(cpidx[F["cat"] == i], minlength=n)).all(), i
    assert (m["k_counts"].sum(1) == m["n_kept"]).all()
    for q in R.HIST_KEYS:
        assert (m[f"core_h_{q}"] == p["h_" + q]).all()
    assert r["candidates"]["ch_k"].size == p["cand"]["midx"].size
    assert int(m["core_n"][0]) == p["core_n"]
    # slices: the P12 chain's own per-file function gives the per-category slice totals
    _, _, e, cat, _ = R.p12.chan_file(str(FULL))
    si = R.p12.sl_index(e)
    for i in R.FLAGS:
        assert (m[f"sl_f{i}"].sum(0) == np.bincount(si[(cat == i) & (si >= 0)], minlength=R.NSL)).all(), i
    assert (m["sl_kept"].sum(0) == np.bincount(si[si >= 0], minlength=R.NSL)).all()
