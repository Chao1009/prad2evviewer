#!/usr/bin/env python3
"""red_pileup.py -- pile-up / exotic reducer of one farm job (package F1, plan_farm_scan_20261219.md D5, D6, Q5).

Purpose: reduce the per-split PR scan npz (pileup_rates.scan with PILEUP_EXOTIC=1) of one run to the additive per-module counts of
pileup_mod.npz, the per-split event counters of events.tsv and the P4 loose candidate rows of candidates.npz.  No analysis code is copied:
  exotic_p4_module_rates.load_file (P4 partial: kept counts, core histograms, loose candidate rows), flags_of / exclusive_category / UNI,
  exotic_p12_rates_vs_energy.chan_file (channel energy E and exclusive category, as the P12 chain) and EDGES / sl_index (slices),
  exotic_p7_cluster_level.row_categories (flagged rows, key = event * 4096 + module), exotic_p10_yield_impact.veto_masks (V3 saturation mask),
  pileup_rates.load (cut pile-up, vetoes, saturated / bad-fit exclusions, event and cluster counters) and PR.module_gain.
Inputs: pileup_reduce(pr_npzs {split: scan npz}, run, rt).  Outputs: dict(mod, events, candidates); the caller (reduce_run.py) writes them.
Thresholds: the exclusive categories use the uniform P2 thresholds (p4.UNI), the ones of the P12 chain.  The core histograms are stored so the
per-run-type thresholds of P4 (derive_thresholds, pooled over run types) can be derived locally.
"""
from __future__ import annotations

import os

os.environ.setdefault("PILEUP_EXOTIC", "1")              # must be set before importing pileup_rates (PR:137)
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_io                                             # noqa: E402

_PA = fs_io.WA / "pileup_analysis"
for _p in (_PA / "exotic_events", _PA):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import pileup_rates as PR                                # noqa: E402
import exotic_p4_module_rates as p4                      # noqa: E402
import exotic_p7_cluster_level as p7                     # noqa: E402
import exotic_p10_yield_impact as p10                    # noqa: E402
import exotic_p12_rates_vs_energy as p12                 # noqa: E402

KMAX = PR.KMAX
FLAGS = p4.FLAGS                                         # 1..5
EDGES = np.array(p12.EDGES, dtype=np.float64)            # slice edges (MeV), last = inf
NSL = len(EDGES) - 1
SMALL_N = p12.SMALL_N
HIST_KEYS = tuple(p4.HB)                                 # core histograms: db, tail, w50, chi2

SL_KEYS = ("sl_kept", "sl_k2", "sl_cut", "sl_f1", "sl_f2", "sl_f3", "sl_f4", "sl_f5", "sl_nclip", "sl_ntrunc")
MOD_KEYS = ("n_kept", "n_keep_veto", "n_big", "n_cut", "n_lone", "n_arr", "k_counts", "f1", "f2", "f3", "f4", "f5",
            "n_sat_nclip", "n_bad_fit", "n_bad", "n_digit", "n_trunc", "dead_splits",
            "b_ref_sum", "b_ref_n", "sig_ref_sum", "sig_ref_n", "n_ref_wf") + SL_KEYS
EVENT_COUNTERS = ("n_seen", "n_trig", "n_lms", "n_pass")


def _pw_axis(z):
    """(index of every scan module on the fs_io PbWO4 axis, -1 for the others)."""
    ax = {n: i for i, n in enumerate(fs_io.pbwo4_modules())}
    names = [str(n) for n in z["mod_name"]]
    to_pw = np.array([ax.get(n, -1) if bool(p) else -1 for n, p in zip(names, z["mod_pwo4"])], dtype=np.int64)
    if (to_pw >= 0).sum() != len(ax):
        raise ValueError(f"scan PbWO4 modules ({(to_pw >= 0).sum()}) differ from fs_io.pbwo4_modules() ({len(ax)})")
    return to_pw, names


def _clusters_or_empty(z, nbr, athr):
    """PR.clusters, with zero counts when the file has no in-window pulse at all (PR.clusters raises IndexError on that degenerate input)."""
    try:
        return _CLUSTERS(z, nbr, athr)
    except IndexError:
        e = np.zeros(0)
        return dict(n_ev_kept=0, n_cl=0, n_cl_emain=0, clip=0, cut=0, cutin=0, dt_all=e, r_all=e, dt_in=e, r_in=e)


_CLUSTERS = PR.clusters


def _pr_load(fn):
    """pileup_rates.load on one scan file (it globs run_*.npz of a directory: a one-file directory of symlinks beside the scan)."""
    d = Path(tempfile.mkdtemp(prefix=".prload_", dir=Path(fn).resolve().parent))
    PR.clusters = _clusters_or_empty                     # runtime patch of the module global (D5 allows it); restored below
    try:
        os.symlink(Path(fn).resolve(), d / "run_x.npz")
        _, D, _, _ = PR.load(d)
    finally:
        PR.clusters = _CLUSTERS
        shutil.rmtree(d, ignore_errors=True)
    (rt_an, dd), = D.items()
    return rt_an, dd


def _split(fn, split, n_pw):
    """Per-split reduction: (mod {key: array}, event row, candidate rows)."""
    t0 = time.monotonic()
    z = np.load(fn, allow_pickle=False)
    to_pw, names = _pw_axis(z)
    run, rt_an = int(z["run"]), str(z["run_type"])
    midx = z["ch_midx"].astype(np.int64)
    sel = z["mod_pwo4"][midx].astype(bool)
    pidx = to_pw[midx]
    k = z["ch_k"].astype(np.int64)
    nclip, trunc_main = z["ch_nclip"].astype(np.int64), z["ch_trunc_main"].astype(bool)
    a, t = z["ch_a"], z["ch_t"]
    amain = PR.main_other(k, a.astype(np.float32), t.astype(np.float32))[1]

    def pw_count(x, w=None):
        return np.bincount(pidx[x], weights=None if w is None else w[x], minlength=n_pw).astype(np.int64)

    def per_module(v):                                   # scan-module array -> PbWO4 axis
        out = np.zeros(n_pw, np.int64)
        out[to_pw[to_pw >= 0]] = np.asarray(v)[to_pw >= 0]
        return out

    # P4 partial: kept counts per scan module, core histograms, loose candidate rows (same code as the local .p4.pkl)
    p = p4.load_file(str(fn))
    mod = {"n_kept": per_module(p["n"])}
    F = p4.flags_of(p["cand"], p4.UNI)
    cpidx = to_pw[p["cand"]["midx"].astype(np.int64)]
    for i in FLAGS:
        mod[f"f{i}"] = np.bincount(cpidx[F["cat"] == i], minlength=n_pw).astype(np.int64)
    mod["k_counts"] = np.zeros((n_pw, KMAX + 1), np.int64)
    for kk in range(KMAX + 1):
        mod["k_counts"][:, kk] = pw_count(sel & (np.minimum(k, KMAX) == kk))

    # P12 channel energy and exclusive category (same function as the P12 chain), aligned to the rows
    rt_chk, run_chk, e, cat, n_nan = p12.chan_file(str(fn))
    gain = PR.module_gain(PR.run_config(run), rt_an, names)
    ok = sel & np.isfinite(gain[midx])
    if int(ok.sum()) != e.size or not np.allclose(e, (amain * gain[midx])[ok].astype(np.float32), rtol=1e-5):
        raise RuntimeError("P12 channel energies do not align with the scan rows")
    si = p12.sl_index(e)
    inslice = si >= 0
    flat = pidx[ok][inslice] * NSL + si[inslice]

    # PR cut pile-up: the rows PR.load keeps (not nclip >= SAT_NCLIP, not chi2/dof > CHI2_MAX) carry cut / big / keep / veto
    _, d = _pr_load(fn)
    excl = (z["ch_nclip"] >= PR.SAT_NCLIP) | (z["ch_chi2"] > PR.CHI2_MAX)
    ch = d["ch"]
    if ch["k"].size != int((~excl).sum()):
        raise RuntimeError("PR.load rows do not align with the scan rows")
    full = {}
    for key in ("cut", "big", "keep", "veto", "arr"):
        full[key] = np.zeros(k.size, bool)
        full[key][~excl] = ch[key]
    mod["n_keep_veto"] = pw_count(sel & full["keep"])
    mod["n_big"] = pw_count(sel & full["big"])
    mod["n_cut"] = pw_count(sel & full["cut"])
    mod["n_lone"] = pw_count(sel & full["veto"])
    mod["n_arr"] = pw_count(sel & full["arr"])
    mod["n_sat_nclip"] = pw_count(sel & (z["ch_nclip"] >= PR.SAT_NCLIP))
    mod["n_bad_fit"] = pw_count(sel & (z["ch_chi2"] > PR.CHI2_MAX))
    mod["n_bad"], mod["n_digit"], mod["n_trunc"] = (per_module(z[q]) for q in ("bad_count", "digit_count", "trunc_count"))
    dead = np.isin(names, [str(x) for x in z["dead_modules"]])
    mod["dead_splits"] = per_module(dead.astype(np.int64))

    # per P12 slice
    rows = {"sl_kept": np.ones(e.size, bool), "sl_k2": k[ok] >= 2, "sl_cut": full["cut"][ok], "sl_nclip": nclip[ok] >= 1,
            "sl_ntrunc": trunc_main[ok], **{f"sl_f{i}": cat == i for i in FLAGS}}
    for key, v in rows.items():
        mod[key] = np.bincount(flat[v[inslice]], minlength=n_pw * NSL).reshape(n_pw, NSL).astype(np.int64)

    # by-products: noise reference per file (mean = sum / n over the files whose module had >= MIN_REF_WAVEFORMS reference waveforms)
    nref, bref, sref = (np.atleast_2d(z[q]) for q in ("mod_n_ref", "mod_b_ref", "mod_sig_ref"))
    good = nref >= PR.MIN_REF_WAVEFORMS
    mod["b_ref_sum"] = per_module(np.where(good & np.isfinite(bref), bref, 0.0).sum(0)).astype(np.float64)
    mod["b_ref_n"] = per_module((good & np.isfinite(bref)).sum(0))
    mod["sig_ref_sum"] = per_module(np.where(good, sref, 0.0).sum(0)).astype(np.float64)
    mod["sig_ref_n"] = per_module(good.sum(0))
    mod["n_ref_wf"] = per_module(nref.sum(0))

    # candidate rows and the flagged rows (V3 join keys, p7.row_categories)
    key, fcat, fraw, _ = p7.row_categories(z)
    sat, _, _, _ = p10.veto_masks(dict(scat=fcat, nmask=np.zeros_like(fcat), cnt=np.ones_like(fcat)))
    cand = {f"ch_{q}": v for q, v in p["cand"].items()}
    cand["ch_midx"] = cpidx.astype(np.int16)             # PbWO4 axis (fs_io.pbwo4_modules()), not the scan's module index
    cand["ch_split"] = np.full(cpidx.size, split, np.int32)
    cand.update(flag_key=key, flag_cat=fcat, flag_raw=fraw, flag_split=np.full(key.size, split, np.int32))
    glob = {f"core_h_{q}": p["h_" + q] for q in HIST_KEYS}
    glob["core_n"] = np.array([p["core_n"]], np.int64)

    cl = d["cl"]
    ev = dict(split=int(split), run=run, analysis_rt=rt_an, **{q: int(z[q]) for q in EVENT_COUNTERS},
              n_kept=int(sel.sum()), n_kept_all_hycal=int(k.size), n_kept_veto=int((sel & full["keep"]).sum()),
              n_ev_arr=int(d["n_ev_arr"]), n_cut=int((sel & full["cut"]).sum()), n_sat_nclip=int(mod["n_sat_nclip"].sum()),
              n_bad_fit=int(mod["n_bad_fit"].sum()), n_flag_rows=int(key.size), n_sat_rows=int(sat.sum()),
              n_ev_with_sat=int(np.unique(key[sat] // 4096).size), n_cand=int(cpidx.size), n_nonfinite_gain=int(n_nan),
              cl_n_ev_kept=int(cl["n_ev_kept"]), cl_n_cl=int(cl["n_cl"]), cl_n_cl_emain=int(cl["n_cl_emain"]), cl_clip=int(cl["clip"]),
              cl_cut=int(cl["cut"]), cl_cutin=int(cl["cutin"]), n_bad_wf=int(z["bad_count"].sum()), n_digit=int(z["digit_count"].sum()),
              n_trunc=int(z["trunc_count"].sum()), scan_wall_s=float(z["wall_s"]), reduce_wall_s=time.monotonic() - t0,
              ev_n_kept_hist=",".join(str(x) for x in np.bincount(np.minimum(z["ev_n_kept"], 20), minlength=21)))
    return mod, glob, ev, cand


def pileup_reduce(pr_npzs: dict, run: int, rt: str) -> dict:
    """pr_npzs {split: PR scan npz} -> dict(mod, events, candidates).  mod keys (module axis = fs_io.pbwo4_modules(), all additive):
    modules, slice_edges (global), n_pass (global, [1]), core_h_<db|tail|w50|chi2> + core_n (global core histograms of P4), and per module
    n_kept, n_keep_veto, n_big, n_cut, n_lone, n_arr, k_counts [n, 7], f1..f5, n_sat_nclip, n_bad_fit, n_bad, n_digit, n_trunc, dead_splits,
    b_ref_sum / b_ref_n, sig_ref_sum / sig_ref_n, n_ref_wf, and per slice [n, 10] sl_kept, sl_k2, sl_cut, sl_f1..sl_f5, sl_nclip, sl_ntrunc."""
    n_pw = len(fs_io.pbwo4_modules())
    mod, glob, events, cands = None, None, [], []
    for split in sorted(pr_npzs):
        m, g, ev, c = _split(pr_npzs[split], split, n_pw)
        ev["rt"] = rt
        events.append(ev)
        cands.append(c)
        mod = m if mod is None else {q: mod[q] + m[q] for q in m}
        glob = g if glob is None else {q: glob[q] + g[q] for q in g}
    if mod is None:                                      # no split: empty result
        mod = {q: np.zeros((n_pw, KMAX + 1) if q == "k_counts" else (n_pw, NSL) if q in SL_KEYS else n_pw,
                           np.float64 if q.endswith("_sum") else np.int64) for q in MOD_KEYS}
        glob = {f"core_h_{q}": np.zeros(p4.HB[q][2], np.int64) for q in HIST_KEYS}
        glob["core_n"] = np.zeros(1, np.int64)
    out = dict(modules=np.array(fs_io.pbwo4_modules()), slice_edges=EDGES,
               n_pass=np.array([sum(e["n_pass"] for e in events)], np.int64), **glob, **mod)
    keys = set(cands[0]) if cands else set()
    candidates = {q: np.concatenate([c[q] for c in cands]) for q in keys}
    return dict(mod=out, events=events, candidates=candidates)
