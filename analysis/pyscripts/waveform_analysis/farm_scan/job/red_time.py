#!/usr/bin/env python3
"""red_time.py -- time-resolution reducer of the farm job (farm_scan F1, D5/D6): seed time minus RF, per PbWO4 module.

time_reduce(bm_npz, rf_dir, report_dir, run, rt, splits[, work]) -> (mod, rows) runs the local cluster_time chain unchanged:
ct_common.table / residuals / ep_mask (-> ts_common.build_clusters, phi, circ_mean, period) and the fit helpers
ct_common.gauss_core / robust_sigma / fwhm_sigma / tail_fraction (via ct_common.summarize).  Nothing is copied; the module globals
below are redirected for the call and restored afterwards (the analysis files are not edited):
  ts_common:  BSCAN_GLOB (the job's bm npz), RF_DIR (rf_dir), CACHE (<work>/ct_cache), PYS (a shim dir under the cache whose
              output/energy_resolution/scan/<dir>/run_<run>.npz symlinks bm_npz: ct_common.ep_dump reads the event numbers there),
              RUN_TYPE[run] (analysis run type label)
  ct_common:  OUT (<work>/ct_cache), EP_DIR (report_dir's parent), RUN_TYPE[run], EP_CFG[label]["dir"] (report_dir's name)
Inputs : bm_npz (BM scan of the run), rf_dir (<run:06d>_<split:05d>.npz RF dumps), report_dir (BM report with thr_clusters.npz).
Outputs: mod = time_mod arrays (modules, edges, hist_all / hist_ep [1152, 400] int32 of r in +-2 ns at 10 ps, n_all / n_ep, sin_*, cos_*,
         p_meas), rows = time_run rows (table run_all | run_ep | split; status ok | sparse | no_ep; ps units).
rt: the output run type (0p73GeV_H2 ... or empty_<E>); empty_<E> is analysed as the H2 run type of the same energy.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_io

WA = fs_io.WA
sys.path.insert(0, str(WA / "timing_states"))
sys.path.insert(0, str(WA / "cluster_time"))
import ct_common as K
import ts_common as C

HIST_EDGES = np.linspace(-2.0, 2.0, 401)                 # ns, 10 ps bins
NMOD = 1152                                             # PbWO4 modules (fs_io.pbwo4_modules)
ANALYSIS_RT = {"empty_0p73": "0p73GeV_H2", "empty_2p24": "2p24GeV_H2", "empty_3p49": "3p49GeV_H2"}


def _label(rt: str) -> str:
    """ct_common run-type label (EP_CFG key) of the analysis run type of rt."""
    d = ANALYSIS_RT.get(rt, rt)
    for lab, c in K.EP_CFG.items():
        if c["dir"] == d:
            return lab
    raise KeyError(f"no cluster_time run type for rt {rt}")


def _hist(r, seed, mod_ix, phi):
    """Per-module histogram of r, counts and sin / cos sums of the fold phase 2 pi phi / P_MEAS (the phase ct_common recentres on)."""
    nm = NMOD
    row = mod_ix[seed]
    h = np.zeros((nm, len(HIST_EDGES) - 1), np.int32)
    ok = row >= 0
    ib = np.floor((r[ok] - HIST_EDGES[0]) / 0.01).astype(np.int64)
    inr = (ib >= 0) & (ib < h.shape[1])
    np.add.at(h, (row[ok][inr], ib[inr]), 1)
    a = 2.0 * np.pi * phi[ok] / K.P_MEAS
    return (h, np.bincount(row[ok], minlength=nm).astype(np.int64), np.bincount(row[ok], np.sin(a), nm),
            np.bincount(row[ok], np.cos(a), nm))


def _summary(d, sample, base):
    """time_run row of one residual dict (ct_common.summarize -> gauss_core, robust_sigma, fwhm_sigma, tail_fraction), values in ps."""
    r = base | dict(table=f"run_{sample}", status="ok")
    n = 0 if d is None else int(d["r"].size)
    r["n"] = n
    if d is not None:
        r |= dict(n_selected=int(d["n_selected"]), n_k1=int(d["n_k1"]), n_modules=int(d["n_mod_used"]))
    s = K.summarize(d["r"]) if n else None
    if s is None or not np.isfinite(s["sig_core"]):
        r["status"] = "no_ep" if sample == "ep" and n == 0 else "sparse"
    elif n < K.SIG_FLOOR_N:
        r["status"] = "sparse"
    if s is not None:
        r |= dict(mu_ps=1e3 * s["mu"], sig_core_ps=1e3 * s["sig_core"], err_core_ps=1e3 * s["err_core"], sig_rob_ps=1e3 * s["sig_rob"],
                  sig_fwhm_ps=1e3 * s["sig_fwhm"], tail3_pct=100 * s["tail3"], std_ps=1e3 * s["std"])
    return r


def time_reduce(bm_npz, rf_dir, report_dir, run, rt, splits, work=None, log=print):
    bm_npz, rf_dir, report_dir = Path(bm_npz).resolve(), Path(rf_dir).resolve(), Path(report_dir).resolve()
    work = Path(work) if work is not None else report_dir.parent
    cache = (work / "ct_cache").resolve()
    shim = cache / "pys_shim"
    lab = _label(rt)
    dirn = K.EP_CFG[lab]["dir"]
    scan = shim / "output" / "energy_resolution" / "scan" / dirn
    scan.mkdir(parents=True, exist_ok=True)
    link = scan / f"run_{run}.npz"
    if link.is_symlink() or link.exists():
        link.unlink()
    link.symlink_to(bm_npz)
    names = [str(n) for n in fs_io.pbwo4_modules()]
    ix = {n: i for i, n in enumerate(names)}
    base = dict(run=int(run), rt=rt, analysis_rt=ANALYSIS_RT.get(rt, rt))
    saved = dict(C=(C.BSCAN_GLOB, C.RF_DIR, C.CACHE, C.PYS), K=(K.OUT, K.EP_DIR), C_rt=C.RUN_TYPE.get(run), K_rt=K.RUN_TYPE.get(run),
                 cfg=dict(K.EP_CFG[lab]))
    C.BSCAN_GLOB = os.path.join(glob_escape(bm_npz.parent), "run_%d.npz")
    C.RF_DIR, C.CACHE, C.PYS = str(rf_dir), str(cache), str(shim)
    K.OUT, K.EP_DIR = str(cache), str(report_dir.parent)
    C.RUN_TYPE[run] = K.RUN_TYPE[run] = lab
    K.EP_CFG[lab] = dict(K.EP_CFG[lab], dir=report_dir.name)
    try:
        cache.mkdir(parents=True, exist_ok=True)
        tab = K.table(run)
        d_all = K.residuals(tab)
        mod_names = np.asarray(tab["mod_name"]).astype(str)
        mix = np.array([ix.get(n, -1) for n in mod_names], np.int64)
        ep_err = None
        d_ep = None
        try:
            tab_ep = K.table(run, ep=True)
            sel, ex, flow = K.ep_mask(run, tab_ep)
            d_ep = K.residuals(tab_ep, sel=sel, extra=ex)
        except Exception as e:                                  # missing / empty thr_clusters.npz, no pool clusters: labelled, not fatal
            ep_err = f"{type(e).__name__}: {e}"
            log(f"[time] e-p sample not available: {ep_err}")
        rows = [_summary(d_all, "all", base), _summary(d_ep, "ep", base)]
        if ep_err:
            rows[1]["note"] = ep_err[:200]
        mod = dict(modules=np.array(names), edges=HIST_EDGES, p_meas=np.float64(K.P_MEAS))
        for tag, d in (("all", d_all), ("ep", d_ep)):
            if d is None or d["r"].size == 0:
                h, n, s_, c_ = _hist(np.zeros(0), np.zeros(0, np.int64), mix, np.zeros(0))
            else:
                h, n, s_, c_ = _hist(d["r"], d["seed"], mix, d["phi"])
            mod |= {f"hist_{tag}": h, f"n_{tag}": n, f"sin_{tag}": s_, f"cos_{tag}": c_}
        for s in splits:
            p = Path(C.rf_path(run, int(s)))
            pr = C.period(dict(np.load(p, allow_pickle=True))) if p.exists() else dict(P=np.nan, err=np.nan, n=0)
            rows.append(base | dict(table="split", split=int(s), status="ok" if np.isfinite(pr["P"]) else "no_rf",
                                    p_meas_ns=pr["P"], p_err_ns=pr["err"], n_spacings=pr["n"]))
        return mod, rows
    finally:
        C.BSCAN_GLOB, C.RF_DIR, C.CACHE, C.PYS = saved["C"]
        K.OUT, K.EP_DIR = saved["K"]
        for m, v in ((C.RUN_TYPE, saved["C_rt"]), (K.RUN_TYPE, saved["K_rt"])):
            if v is None:
                m.pop(run, None)
            else:
                m[run] = v
        K.EP_CFG[lab] = saved["cfg"]


def glob_escape(p):
    import glob
    return glob.escape(str(p)).replace("%", "%%")
