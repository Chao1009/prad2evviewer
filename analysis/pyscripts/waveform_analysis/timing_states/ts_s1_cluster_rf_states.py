#!/usr/bin/env python3
"""ts_s1_cluster_rf_states.py -- S1 of the timing_states plan: discrete t_cluster - t_RF states per seed module.

Per BSCAN run (one process per run):
  clusters  cluster table output/timing_states/clusters_<run>.npz (ts_common.build_clusters; D2, D12)
  fit       per PbWO4 seed module and definition d (t_seed, t_mean, t_ew): D7 on phi_d under `raw` and `tcal`
            (seed: tcal = centre shift of the raw fit, exact because discreteness is shift invariant; mean and ew:
            refit, the member offsets differ per cluster); fewer than 2000 clusters -> `insufficient`
  extra     must-report and flagged module-runs: fixed P = 4.008, `tcal` from scratch (verification of the shift),
            `tcal+rf`, event-relative dt (D2 secondary); walk diagnostic (amplitude vs window position)
  report    TSV, walk TSV, PDF
USAGE   python3 ts_s1_cluster_rf_states.py [clusters|fit|extra|report|all] [--runs R ...] [--modules W598 ...]
        [--parallel N] ; --modules restricts fit and extra to those modules and writes `_sub` files (first pass)
Outputs  ts_S1_cluster_rf_states_20261121.pdf / .tsv, ts_S1_walk_20261121.tsv here; caches output/timing_states/.
"""
from __future__ import annotations

import argparse
import os
import pickle
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ts_common as C

N_MIN = 2000                  # D4: clusters per module-run for a verdict
TOP_N = 20                    # flagged module-runs per run type
SEP_TOL = 0.3                 # ns, separation change between conventions that counts as a different state set
AMP_EDGES = (100.0, 300.0, 1000.0, np.inf)
POS_EDGES = np.arange(130.0, 190.1, 5.0)
SUBKEYS = ("t_seed", "t_mean", "t_ew", "t_seed_c", "t_mean_c", "t_ew_c", "t_rf_near", "t_rf_near_c", "P_meas", "seed",
           "a_seed", "seed_only", "ev", "split", "ev_number")
COLS = ("run", "run_type", "module", "d", "conv", "fixedP", "n", "status", "k", "mu_c", "centres_rel", "centres_abs", "seps",
        "weights", "weight_lo", "weight_hi", "widths", "dbic", "robust_sigma", "kurtosis", "seed_only_frac", "n_peaks", "dbic_best", "reject",
        "flagged", "flagged_tcal", "must_report", "period_dependent", "offset_dependent", "offset_verified", "method", "P")


def tag_of(modules):
    return "_sub" if modules else ""


def pkl_path(kind, run, tag):
    return os.path.join(C.CACHE, f"s1_{kind}_{run}{tag}.pkl")


def lst(v, f="%.4f"):
    return ",".join(f % x for x in np.asarray(v).ravel())


def make_row(run, rt, name, d, conv, fixedP, cell, n, so, P, must, method="fit"):
    ok_n = n >= N_MIN
    status = "insufficient" if not ok_n else ("multi-state" if cell.k >= 2 else "continuous")
    full = cell.labels is not None
    return dict(run=run, run_type=rt, module=name, d=d, conv=conv, fixedP=int(fixedP), n=int(n), status=status,
                k=int(cell.k) if full else "", mu_c=("%.4f" % cell.mu_c) if full else "",
                centres_rel=lst(cell.centres), centres_abs=lst(cell.centres_abs), seps=lst(cell.seps),
                weights=lst(cell.weights, "%.4f"), weight_lo=lst(cell.weight_lo, "%.4f"), weight_hi=lst(cell.weight_hi, "%.4f"),
                widths=lst(cell.widths), dbic=("%.2f" % cell.dbic) if full else "",
                robust_sigma=("%.4f" % cell.robust_sigma) if full else "", kurtosis=("%.3f" % cell.kurtosis) if full else "",
                seed_only_frac="%.4f" % so, n_peaks=cell.n_peaks if full else "",
                dbic_best=("%.2f" % (cell.bic[0] - min(cell.bic[1], cell.bic[2]))) if full else "", reject=cell.reject if full else "", flagged=0, flagged_tcal=0, must_report=int(must),
                period_dependent="na", offset_dependent="na", offset_verified=0, method=method, P="%.6f" % P)


def shift_cell(cell, shift, P):
    """Cell with the centre shifted by `shift` ns modulo P (an offset convention is a shift of phi); the rest unchanged."""
    import copy
    c = copy.copy(cell)
    c.mu_c = float(C.fold(cell.mu_c + shift, P))
    c.centres_abs = C.fold(cell.centres_abs + shift, P)
    return c


def fit(x, P, floor_n=N_MIN, must=False):
    from ts_common import discreteness, Cell
    if x.size < (20 if must else floor_n):
        return Cell(n=int(x.size))
    return discreteness(x, "phi", P)


def module_slices(tab):
    seed = tab["seed"].astype(np.int64)
    order = np.argsort(seed, kind="stable")
    cnt = np.bincount(seed, minlength=len(tab["mod_name"]))
    start = np.r_[0, np.cumsum(cnt)]
    return order, cnt, start


def sub_of(tab, idx, keys=SUBKEYS):
    return {k: tab[k][idx] for k in keys} | {"mod_name": tab["mod_name"]}


# ------------------------------------------------------------------------------------------------------------
def fit_run(job):
    run, mods, tag = job
    t0 = time.monotonic()
    tab = C.clusters(run)
    names = [str(n) for n in tab["mod_name"]]
    rt = str(tab["run_type"])
    toff = tab["toff"]
    assert np.allclose(toff, C.offsets("tcal", names), atol=1e-6), "TCAL name-keyed offsets differ from BM geo"
    pw = tab["mod_pwo4"]
    order, cnt, start = module_slices(tab)
    must = C.must_report()
    rows = []
    for i, nm in enumerate(names):
        if not pw[i] or (mods and nm not in mods) or (cnt[i] == 0 and nm not in must):
            continue
        idx = order[start[i]:start[i + 1]]
        sub = sub_of(tab, idx)
        n = len(idx)
        P = float(np.nanmean(sub["P_meas"])) if n else 4.00771
        so = float(sub["seed_only"].mean()) if n else 0.0
        im = nm in must
        for d in C.DEFS:
            cr = fit(C.phi(sub, d, "raw"), P, must=im)
            rows.append(make_row(run, rt, nm, d, "raw", 0, cr, n, so, P, im))
            if d == "seed":
                ct, meth = shift_cell(cr, -toff[i], P), "shift"
            else:
                ct, meth = fit(C.phi(sub, d, "tcal"), P, must=im), "fit"
            rows.append(make_row(run, rt, nm, d, "tcal", 0, ct, n, so, P, im, meth))
    out = dict(run=run, rows=rows, wall=time.monotonic() - t0, n_cl=len(tab["ev"]), rt=rt)
    with open(pkl_path("fit", run, tag), "wb") as fh:
        pickle.dump(out, fh)
    return f"[fit] run {run}: {len(rows)} rows, {out['wall']:.0f} s"


# ------------------------------------------------------------------------------------------------------------
def choose_flagged(tag, runs, conv="raw"):
    """Flagged module-runs: status multi-state (k >= 2, n >= N_MIN) under any d on `conv` (plan: raw; `tcal` is the added
    list, because raw t_mean / t_ew mix member modules' TCAL offsets); at most TOP_N per run type ranked by the largest
    dbic.  Returns (set of (run, module), n_multi_any per run type (uncapped))."""
    cand = {}
    for r in runs:
        o = pickle.load(open(pkl_path("fit", r, tag), "rb"))
        for q in o["rows"]:
            if q["conv"] == conv and q["fixedP"] == 0 and q["status"] == "multi-state":
                key = (r, q["module"])
                cand[key] = max(cand.get(key, 0.0), float(q["dbic"]))
    by_rt, n_any = {}, {}
    for (r, m), s in cand.items():
        by_rt.setdefault(C.RUN_TYPE[r], []).append((s, r, m))
    flagged = set()
    for rt, v in by_rt.items():
        n_any[rt] = len(v)
        for s, r, m in sorted(v, reverse=True)[:TOP_N]:
            flagged.add((r, m))
    return flagged, n_any


def circ_stats(x, P):
    """circular mean (ns), its standard error (ns) from the resultant length, n."""
    a = 2 * np.pi * np.asarray(x, np.float64) / P
    n = a.size
    if n < 30:
        return np.nan, np.nan, n
    cm, sm = np.cos(a).mean(), np.sin(a).mean()
    R = min(np.hypot(cm, sm), 1 - 1e-12)
    mu = P / (2 * np.pi) * np.arctan2(sm, cm)
    sd = P / (2 * np.pi) * np.sqrt(-2 * np.log(R))
    return mu, sd / np.sqrt(n), n


def wls_slope(xc, y, e):
    ok = np.isfinite(y) & np.isfinite(e) & (e > 0)
    if ok.sum() < 3:
        return np.nan, np.nan, int(ok.sum())
    w = 1 / e[ok] ** 2
    X = np.vstack([np.ones(ok.sum()), xc[ok]]).T
    cov = np.linalg.inv(X.T @ (X * w[:, None]))
    beta = cov @ (X.T @ (w * y[ok]))
    chi2 = float((w * (y[ok] - X @ beta) ** 2).sum())
    dof = max(ok.sum() - 2, 1)
    return float(beta[1]), float(np.sqrt(cov[1, 1] * max(chi2 / dof, 1.0))), int(ok.sum())


def ols_reg(pos, la, y, tp, harm=True, with_pos=True, with_amp=True):
    """OLS of y (ps) on [1, (cos, sin of 2 pi t/4 and 4 pi t/4 ns when harm), pos, log10 A]; returns dict of coefficient and
    standard error per term (pos ps/ns, amp ps/decade, h1, h2 = amplitudes of the 4 ns and 2 ns harmonics in ps)."""
    cols, names = [np.ones(y.size)], ["c"]
    if harm:
        for k in (1, 2):
            cols += [np.cos(2 * np.pi * k * tp / 4.0), np.sin(2 * np.pi * k * tp / 4.0)]
            names += [f"c{k}", f"s{k}"]
    if with_pos:
        cols.append(pos - pos.mean()), names.append("pos")
    if with_amp:
        cols.append(la - la.mean()), names.append("amp")
    X = np.vstack(cols).T
    cov = np.linalg.inv(X.T @ X)
    beta = cov @ (X.T @ y)
    s2 = ((y - X @ beta) ** 2).sum() / max(y.size - X.shape[1], 1)
    se = np.sqrt(np.diag(cov) * s2)
    out = {nm: (b, e) for nm, b, e in zip(names, beta, se)}
    for k in (1, 2):
        if f"c{k}" in out:
            c, sn = out[f"c{k}"][0], out[f"s{k}"][0]
            out[f"h{k}"] = (float(np.hypot(c, sn)), float(np.hypot(out[f"c{k}"][1], out[f"s{k}"][1]) / np.sqrt(2)))
    return out


def walk_rows(scope, run, x, pos, a, P, extra=None):
    """Walk slopes of the recentred phi x (ns): position (5 ns bins) overall and within amplitude bins, amplitude overall and
    within position terciles, partial regression; x, pos, a flat arrays (in-time window 130-190 ns only)."""
    rows = []
    fin = np.isfinite(x) & np.isfinite(pos) & np.isfinite(a) & (a > 0)
    x, pos, a = x[fin], pos[fin], a[fin]
    ia = np.digitize(a, AMP_EDGES) - 1
    inwin = (pos >= POS_EDGES[0]) & (pos < POS_EDGES[-1])
    la = np.log10(a)
    pc = 0.5 * (POS_EDGES[1:] + POS_EDGES[:-1])
    ip = np.digitize(pos, POS_EDGES) - 1

    def pos_slope(m, lab):
        mu, er, nb = [], [], []
        for b in range(len(pc)):
            s = m & inwin & (ip == b)
            q = circ_stats(x[s], P)
            mu.append(q[0] * 1e3), er.append(q[1] * 1e3), nb.append(q[2])
        mu, er, nb = np.array(mu), np.array(er), np.array(nb)
        good = nb >= 50
        sl, se, nbin = wls_slope(pc, np.where(good, mu, np.nan), er)
        rows.append(dict(run=run, scope=scope, vary="pos", fixed=lab, slope=sl, err=se, unit="ps/ns", n_bins=nbin,
                         n=int(nb[good].sum()), mu=";".join("%.1f" % v for v in mu), nb=";".join(str(v) for v in nb)))

    pos_slope(np.ones(x.size, bool), "all")
    for j in range(3):
        pos_slope(ia == j, f"A{j}")
    # amplitude slope vs log10 A, overall and within position terciles (of the in-window sample)
    qs = np.quantile(pos[inwin], [1 / 3, 2 / 3]) if inwin.sum() > 100 else [np.inf, np.inf]
    ipt = np.digitize(pos, qs)
    for lab, m in [("all", inwin)] + [(f"T{j}", inwin & (ipt == j)) for j in range(3)]:
        mu, er, xs = [], [], []
        for j in range(3):
            s = m & (ia == j)
            q = circ_stats(x[s], P)
            if q[2] >= 50:
                mu.append(q[0] * 1e3), er.append(q[1] * 1e3), xs.append(np.median(la[s]))
        sl, se, nbin = wls_slope(np.array(xs), np.array(mu), np.array(er)) if len(xs) >= 3 else (np.nan, np.nan, len(xs))
        rows.append(dict(run=run, scope=scope, vary="amp", fixed=lab, slope=sl, err=se, unit="ps/decade", n_bins=nbin,
                         n=int(m.sum()), mu=";".join("%.1f" % v for v in mu), nb=""))
    # regressions on the clusters with |phi_c| <= 1 ns (ps): without the 4 ns harmonics (partial_*) and with them (reg_*)
    tp = np.mod(pos, 4.0)
    t_ok = inwin & (np.abs(x) <= 1.0)

    def reg_rows(vary, fixed, m, **kw):
        if m.sum() < 500:
            return
        o = ols_reg(pos[m], la[m], x[m] * 1e3, tp[m], **kw)
        key = "pos" if "pos" in vary else "amp"
        rows.append(dict(run=run, scope=scope, vary=vary, fixed=fixed, slope=o[key][0], err=o[key][1],
                         unit="ps/ns" if key == "pos" else "ps/decade", n_bins=0, n=int(m.sum()),
                         mu=("h1 %.1f+-%.1f;h2 %.1f+-%.1f" % (o["h1"] + o["h2"])) if "h1" in o else "", nb=""))

    reg_rows("partial_pos", "logA", t_ok, harm=False)
    reg_rows("partial_amp", "pos", t_ok, harm=False)
    reg_rows("reg_pos", "all", t_ok)
    reg_rows("reg_amp", "all", t_ok)
    for j in range(3):
        reg_rows("reg_pos", f"A{j}", t_ok & (ia == j))
        reg_rows("reg_amp", f"T{j}", t_ok & (ipt == j))
    # the 4 ns harmonic alone: first-harmonic amplitude of phi vs t mod 4 (no pos, no amp terms)
    if t_ok.sum() > 500:
        o = ols_reg(pos[t_ok], la[t_ok], x[t_ok] * 1e3, tp[t_ok], with_pos=False, with_amp=False)
        rows.append(dict(run=run, scope=scope, vary="harm4", fixed="all", slope=o["h1"][0], err=o["h1"][1], unit="ps", n_bins=0,
                         n=int(t_ok.sum()), mu="h2 %.1f+-%.1f" % o["h2"], nb=""))
    return rows


def extra_run(job):
    """Must-report and flagged module-runs of one run (modules list): fixed P, tcal from scratch, tcal+rf, dt; walk."""
    run, modules, tag = job
    t0 = time.monotonic()
    tab = C.clusters(run)
    names = [str(n) for n in tab["mod_name"]]
    rt = str(tab["run_type"])
    pw = tab["mod_pwo4"]
    order, cnt, start = module_slices(tab)
    toff = tab["toff"]
    rfo = C.offsets("tcal+rf", names) - C.offsets("tcal", names)
    must = C.must_report()
    rows, verify, dts = [], [], {}
    # hits for dt: PbWO4 non-extra hits with h_a >= A_MIN, tcal frame
    z = np.load(C.glob.glob(C.BSCAN_GLOB % run)[0], allow_pickle=True)
    keepm = pw[z["h_mod"]] & ~z["h_extra"] & (z["h_a"] >= C.A_MIN)
    hev, hmod = z["h_ev"][keepm].astype(np.int64), z["h_mod"][keepm].astype(np.int64)
    ht = z["h_t"][keepm].astype(np.float64) - toff[hmod]
    del z
    for nm in modules:
        i = names.index(nm)
        idx = order[start[i]:start[i + 1]]
        sub = sub_of(tab, idx)
        n = len(idx)
        im = nm in must
        P = float(np.nanmean(sub["P_meas"])) if n else 4.00771
        so = float(sub["seed_only"].mean()) if n else 0.0
        for d in C.DEFS:
            cf = fit(C.phi(sub, d, "raw", C.P_FIX), C.P_FIX, must=im)
            rows.append(make_row(run, rt, nm, d, "raw", 1, cf, n, so, C.P_FIX, im))
            ct = fit(C.phi(sub, d, "tcal"), P, must=im)                      # tcal from scratch (edge recomputed)
            rows.append(make_row(run, rt, nm, d, "tcal", 0, ct, n, so, P, im, "scratch") | {"offset_verified": 1})
            if ct.n >= 20:
                rows.append(make_row(run, rt, nm, d, "tcal+rf", 0, shift_cell(ct, -rfo[i], P), n, so, P, im, "shift"))
        # dt: t_seed(tcal) minus the median of the other PbWO4 hits (a >= 100, >= 3) of the event
        ev = sub["ev"].astype(np.int64)
        lo, hi = np.searchsorted(hev, ev), np.searchsorted(hev, ev, side="right")
        dt = np.full(n, np.nan)
        for j in range(n):
            if hi[j] - lo[j] >= 3:
                dt[j] = C.dt_ref(sub["t_seed_c"][j], i, hmod[lo[j]:hi[j]], ht[lo[j]:hi[j]], np.full(hi[j] - lo[j], 1e9), pw)
        ok = np.isfinite(dt)
        dts[nm] = dt[ok].astype(np.float32)
        cd = fit(C.fold(dt[ok], 4 * P), 4 * P, must=im)          # unfolded to 4 P: a state a multiple of P away stays visible
        rows.append(make_row(run, rt, nm, "dt", "tcal", 0, cd, int(ok.sum()), so, 4 * P, im))
    # walk: modules with >= N_MIN clusters, recentred on their own circular mean; population and the extra modules
    xs, ps, aa = [], [], []
    wrows, curves = [], {}
    for i, nm in enumerate(names):
        if not pw[i] or cnt[i] < (N_MIN if nm not in modules else 200):
            continue
        idx = order[start[i]:start[i + 1]]
        sub = sub_of(tab, idx)
        P = float(np.nanmean(sub["P_meas"]))
        ph = C.phi(sub, "seed", "raw")
        x = C.fold(ph - C.circ_mean(ph, P), P)
        if cnt[i] >= N_MIN:
            xs.append(x), ps.append(sub["t_seed"]), aa.append(sub["a_seed"])
        if nm in modules:
            wrows += walk_rows(nm, run, x, sub["t_seed"].astype(np.float64), sub["a_seed"].astype(np.float64), P)
    if xs:
        Pp = float(np.nanmean(tab["P_meas"]))
        X, Pp_, A_ = np.concatenate(xs), np.concatenate(ps).astype(np.float64), np.concatenate(aa).astype(np.float64)
        wrows += walk_rows("PbWO4", run, X, Pp_, A_, Pp)
        ok = np.isfinite(A_) & (A_ > 0) & (np.abs(X) <= 1.0)
        curves = {}
        for nm_, v, ed in (("mod4", np.mod(Pp_, 4.0), np.arange(0, 4.01, 0.5)), ("amp", A_, np.array([100, 200, 400, 800, 1600, 3200, 1e9])),
                           ("pos", Pp_, np.arange(146.0, 166.1, 2.0))):
            ib = np.digitize(v, ed) - 1
            curves[nm_] = (0.5 * (ed[1:] + ed[:-1]) if nm_ != "amp" else np.sqrt(ed[:-1] * np.minimum(ed[1:], 6400)),
                           [circ_stats(X[ok & (ib == b)], Pp) for b in range(len(ed) - 1)])
    out = dict(run=run, rows=rows, dt=dts, walk=wrows, curves=curves, wall=time.monotonic() - t0, modules=list(modules))
    with open(pkl_path("extra", run, tag), "wb") as fh:
        pickle.dump(out, fh)
    return f"[extra] run {run}: {len(modules)} modules, {len(rows)} rows, {out['wall']:.0f} s"


# ------------------------------------------------------------------------------------------------------------
def merge_rows(tag, runs, flagged, flagged_t):
    """Fit rows with the extra rows merged (scratch tcal rows replace the shifted seed tcal rows); flags set."""
    rows = []
    extra_by = {}
    for r in runs:
        o = pickle.load(open(pkl_path("fit", r, tag), "rb"))
        ex = pickle.load(open(pkl_path("extra", r, tag), "rb")) if os.path.exists(pkl_path("extra", r, tag)) else None
        keyed = {(q["module"], q["d"], q["conv"], q["fixedP"]): q for q in o["rows"]}
        if ex:
            for q in ex["rows"]:
                keyed[(q["module"], q["d"], q["conv"], q["fixedP"])] = q
            extra_by[r] = ex
        rows += list(keyed.values())
    # flags: flagged, period_dependent (k at P_meas vs 4.008, raw), offset_dependent (raw vs tcal)
    idx = {(q["run"], q["module"], q["d"], q["conv"], q["fixedP"]): q for q in rows}
    for q in rows:
        q["flagged"] = int((q["run"], q["module"]) in flagged)
        q["flagged_tcal"] = int((q["run"], q["module"]) in flagged_t)
    for (r, m, d, cv, fp), q in idx.items():
        if cv == "raw" and fp == 0:
            qf = idx.get((r, m, d, "raw", 1))
            if qf is not None and q["k"] != "" and qf["k"] != "":
                pd_ = int(q["k"] != qf["k"])
                q["period_dependent"] = qf["period_dependent"] = pd_
            qt = idx.get((r, m, d, "tcal", 0))
            if qt is not None and q["k"] != "" and qt["k"] != "":
                a = [float(v) for v in q["seps"].split(",") if v]
                b = [float(v) for v in qt["seps"].split(",") if v]
                od = int(q["k"] != qt["k"] or (len(a) == len(b) and any(abs(u - v) > SEP_TOL for u, v in zip(a, b))))
                q["offset_dependent"] = qt["offset_dependent"] = od
    return rows, extra_by


def write_tsv(rows, tag, hdr):
    path = os.path.join(C.HERE, f"ts_S1_cluster_rf_states_{C.STAMP}{tag}.tsv")
    order = {r: i for i, r in enumerate(C.RUNS)}
    dord = {"seed": 0, "mean": 1, "ew": 2, "dt": 3}
    rows = sorted(rows, key=lambda q: (order[q["run"]], q["module"], dord[q["d"]], q["conv"], q["fixedP"]))
    with open(path, "w") as fh:
        for h in hdr:
            fh.write("# " + h + "\n")
        fh.write("\t".join(COLS) + "\n")
        for q in rows:
            fh.write("\t".join(str(q[c]) for c in COLS) + "\n")
    return path


def header(runs):
    import ast
    tab = np.load(C.clusters_path(runs[0]), allow_pickle=False)
    return [f"ts_s1_cluster_rf_states.py {C.STAMP}; one row per (run, module, d, conv, fixedP); lists comma-joined; phi = fold(t_d - t_RF,nearest A, P), P = P_meas of the split "
            f"(fixedP 0) or 4.008 (fixedP 1); centres_* in ns (rel = to mu_c, abs = folded); conv raw / tcal (minus TCAL) / tcal+rf (minus TCAL and RFOFF 24840)",
            "selection: control-gate clusterer of the run type (gate per BM.CONTROL_GATE; hit times TCAL-calibrated as BM.TIME_OFFSETS), seed >= BM.MIN_CENTER_E, exactly one cluster above 200 MeV, E_cl >= 200 MeV, PbWO4 seed (BM.EVAL_REGIONS True during the cluster_events call only, lifting the pool cut; the value below is the module default), events with an RF A edge; "
            "member cut for t_mean/t_ew: h_k == 1, h_a >= 100, |t_cal - t_seed_cal| <= 20 ns, extra pulses excluded, seed always counts; status insufficient: n < 2000 (must-report rows carry numbers at any n >= 20)",
            "method: fit = EM on the cell, shift = tcal centre shift of the raw seed fit (exact), scratch = tcal phi recomputed with the TCAL-shifted t and nearest edge, refit; period_dependent: k differs between P_meas and 4.008 (raw, flagged+must-report only); "
            f"offset_dependent: k or a separation (> {SEP_TOL} ns) differs between raw and tcal; flagged: raw k >= 2 under any d, top {TOP_N} by dbic per run type; dt rows: fold(t_seed_c - median other PbWO4 hits (a>=100, >=3), 4 P) i.e. unfolded over +-2 P (column P = 4 P_meas), n = events with a dt; dbic_best = BIC(1) - min(BIC(2), BIC(3)) before the acceptance rules, reject = why a k >= 2 candidate was refused (dbic, weight, broad: width >= P/4, floor)",
            "BM defaults at clustering (run %d): %s" % (runs[0], str(tab["bm_defaults"]))]


# ------------------------------------------------------------------------------------------------------------
def counts_page(rows, pdf, plt):
    from ts_common import wilson
    for conv in ("raw", "tcal"):
        fig = plt.figure(figsize=(11, 8.5))
        ax = fig.add_axes([0.02, 0.02, 0.96, 0.92])
        ax.axis("off")
        ax.set_title(f"S1: per run type, module-runs with k = 1, 2, 3 and insufficient (n < {N_MIN}); {conv}; fraction with Wilson 68 %",
                     fontsize=10)
        lines = []
        for rt in dict.fromkeys(C.RUN_TYPE.values()):
            lines.append(f"{rt}   (runs {', '.join(str(r) for r in C.RUNS if C.RUN_TYPE[r] == rt)})")
            for d in C.DEFS:
                sel = [q for q in rows if C.RUN_TYPE[q["run"]] == rt and q["d"] == d and q["conv"] == conv and q["fixedP"] == 0]
                nt = len(sel)
                if not nt:
                    continue
                ins = sum(q["status"] == "insufficient" for q in sel)
                ks = [sum(q["status"] != "insufficient" and q["k"] == k for q in sel) for k in (1, 2, 3)]
                f = lambda c: "%4d %5.1f%% +%.1f-%.1f" % (c, 100 * wilson(c, nt)[0], max(100 * wilson(c, nt)[2], 0.0), max(100 * wilson(c, nt)[1], 0.0))   # noqa: E731
                lines.append(f"   {d:5s} module-runs {nt:5d}   k=1 {f(ks[0])}   k=2 {f(ks[1])}   k=3 {f(ks[2])}   insufficient {f(ins)}")
            lines.append("")
        ax.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=6.8)
        pdf.savefig(fig)
        plt.close(fig)


def phi_hist(ax, x, P, row, title):
    """histogram of phi about mu_c with the mixture overlay of the row."""
    mu = float(row["mu_c"]) if row and row["mu_c"] != "" else C.circ_mean(x, P)
    xc = C.fold(x - mu, P)
    ax.hist(xc, bins=np.arange(-P / 2, P / 2 + 0.05, 0.1), color="0.75", density=True)
    if row and row["k"] != "" and row["centres_rel"]:
        c = [float(v) for v in row["centres_rel"].split(",")]
        w = [float(v) for v in row["weights"].split(",")]
        s = [float(v) for v in row["widths"].split(",")]
        g = np.linspace(-P / 2, P / 2, 600)
        tot = 0
        for ci, wi, si in zip(c, w, s):
            y = sum(wi / (si * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((g + j * P - ci) / si) ** 2) for j in (-1, 0, 1))
            tot = tot + y
            ax.plot(g, y, lw=0.7)
        ax.plot(g, tot, "k", lw=0.9)
    ax.set_title(title, fontsize=5.5)
    ax.tick_params(labelsize=6)


def must_pages(tab_of, rows, extra_by, pdf, plt, runs, conv):
    idx = {(q["run"], q["module"], q["d"], q["conv"], q["fixedP"]): q for q in rows}
    for r in runs:
        tab = tab_of(r)
        names = [str(n) for n in tab["mod_name"]]
        order, cnt, start = module_slices(tab)
        fig, ax = plt.subplots(3, 4, figsize=(11, 8.5))
        fig.suptitle(f"run {r} ({C.RUN_TYPE[r]}): phi = t_d - t_RF ({conv}, folded about mu_c, mixture overlay), and dt; must-report modules",
                     fontsize=9)
        for a, nm in enumerate(C.must_report()):
            i = names.index(nm)
            sub = sub_of(tab, order[start[i]:start[i + 1]])
            for b, d in enumerate(C.DEFS):
                q = idx.get((r, nm, d, conv, 0))
                P = float(q["P"]) if q else 4.00771
                x = C.phi(sub, d, conv, P) if len(sub["seed"]) else np.zeros(0)
                if x.size:
                    phi_hist(ax[a, b], x, P, q, f"{nm} {d}: n {q['n']} k {q['k']} sig {q['robust_sigma']}\nabs [{q['centres_abs']}] w [{q['weights']}]")
            ex = extra_by.get(r)
            q = idx.get((r, nm, "dt", "tcal", 0))
            if ex and nm in ex["dt"] and ex["dt"][nm].size:
                phi_hist(ax[a, 3], ex["dt"][nm].astype(np.float64), float(q["P"]), q, f"{nm} dt: n {q['n']} k {q['k']}\n[{q['centres_abs']}]")
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        pdf.savefig(fig)
        plt.close(fig)


def flagged_pages(tab_of, rows, extra_by, flagged, pdf, plt, conv):
    idx = {(q["run"], q["module"], q["d"], q["conv"], q["fixedP"]): q for q in rows}
    for rt in dict.fromkeys(C.RUN_TYPE.values()):
        fl = [(r, m) for (r, m) in flagged if C.RUN_TYPE[r] == rt]
        fl.sort(key=lambda rm: -max(float(idx[(rm[0], rm[1], d, conv, 0)]["dbic"] or 0) for d in C.DEFS if (rm[0], rm[1], d, conv, 0) in idx))
        for p0 in range(0, len(fl), 4):
            chunk = fl[p0:p0 + 4]
            fig, ax = plt.subplots(len(chunk), 4, figsize=(11, 2.4 * len(chunk) + 0.6), squeeze=False)
            fig.suptitle(f"{rt}: flagged ({conv}) module-runs {p0 + 1}-{p0 + len(chunk)} of {len(fl)} ({conv} phi_d and dt)", fontsize=9)
            for a, (r, nm) in enumerate(chunk):
                tab = tab_of(r)
                names = [str(n) for n in tab["mod_name"]]
                order, cnt, start = module_slices(tab)
                i = names.index(nm)
                sub = sub_of(tab, order[start[i]:start[i + 1]])
                for b, d in enumerate(C.DEFS):
                    q = idx[(r, nm, d, conv, 0)]
                    phi_hist(ax[a, b], C.phi(sub, d, conv, float(q["P"])), float(q["P"]), q,
                             f"{r} {nm} {d}: n {q['n']} k {q['k']} dBIC {q['dbic']}\nabs [{q['centres_abs']}] w [{q['weights']}]")
                ex = extra_by.get(r)
                q = idx.get((r, nm, "dt", "tcal", 0))
                if ex and nm in ex["dt"] and ex["dt"][nm].size:
                    phi_hist(ax[a, 3], ex["dt"][nm].astype(np.float64), float(q["P"]), q, f"{r} {nm} dt: n {q['n']} k {q['k']}")
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            pdf.savefig(fig)
            plt.close(fig)


def map_pages(tab_of, rows, pdf, plt):
    from matplotlib.patches import Rectangle
    from matplotlib.colors import ListedColormap
    cols = {0: "#ffffff", 1: "#c8d4e3", 2: "#f28e2b", 3: "#c0392b"}
    for rt in dict.fromkeys(C.RUN_TYPE.values()):
        run0 = next(r for r in C.RUNS if C.RUN_TYPE[r] == rt)
        tab = tab_of(run0)
        names = [str(n) for n in tab["mod_name"]]
        fig, ax = plt.subplots(1, 3, figsize=(11, 4.2))
        fig.suptitle(f"{rt}: k of phi_d per seed module (raw), maximum over the runs of the type; white = insufficient / no clusters", fontsize=9)
        for a, d in zip(ax, C.DEFS):
            kmax = {}
            for q in rows:
                if C.RUN_TYPE[q["run"]] == rt and q["d"] == d and q["conv"] == "raw" and q["fixedP"] == 0 and q["status"] != "insufficient":
                    kmax[q["module"]] = max(kmax.get(q["module"], 0), int(q["k"]))
            for i, nm in enumerate(names):
                if tab["mod_pwo4"][i]:
                    a.add_patch(Rectangle((tab["mod_x"][i] - tab["mod_sx"][i] / 2, tab["mod_y"][i] - tab["mod_sy"][i] / 2),
                                          tab["mod_sx"][i], tab["mod_sy"][i], fc=cols[min(kmax.get(nm, 0), 3)], ec="0.6", lw=0.15))
            for nm in C.must_report():
                i = names.index(nm)
                a.plot(tab["mod_x"][i], tab["mod_y"][i], "k*", ms=5)
            xs = tab["mod_x"][tab["mod_pwo4"]]
            a.set_xlim(xs.min() - 20, xs.max() + 20)
            a.set_ylim(xs.min() - 20, xs.max() + 20)
            a.set_aspect("equal")
            a.set_title(f"{d}: k1 {sum(v == 1 for v in kmax.values())}, k2 {sum(v == 2 for v in kmax.values())}, "
                        f"k3 {sum(v >= 3 for v in kmax.values())}  (* must-report)", fontsize=7)
            a.tick_params(labelsize=6)
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        pdf.savefig(fig)
        plt.close(fig)


def walk_pages(extra_by, pdf, plt):
    def fmt(w, v, f, w_=6, pr=1):
        q = next((q for q in w if q["vary"] == v and q["fixed"] == f), None)
        return ("%+*.*f+-%.*f" % (w_, pr, q["slope"], pr, q["err"])) if q and np.isfinite(q["slope"]) else "    n/a     "

    fig = plt.figure(figsize=(11, 8.5))
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.92])
    ax.axis("off")
    ax.set_title("S1 walk diagnostic, whole PbWO4 population per run: phi_seed (module-recentred), regression slopes (ps/ns of window position, "
                 "ps/decade of h_a; |phi_c| <= 1 ns)", fontsize=8.5)
    L = ["run   | binned (5 ns bins of window position, h_a bins), circular means: pos all |A0 |A1 |A2   | amp all", ""]
    L2 = ["run   | OLS with the 4 ns and 2 ns harmonics: pos all |A0 |A1 |A2   | amp all |T0 |T1 |T2   | 4 ns harmonic amplitude (ps)", ""]
    for r, ex in extra_by.items():
        w = [q for q in ex["walk"] if q["scope"] == "PbWO4"]
        L.append(f"{r} | " + " ".join(fmt(w, v, f, 6, 1) for v, f in (("pos", "all"), ("pos", "A0"), ("pos", "A1"), ("pos", "A2"), ("amp", "all"))))
        L2.append(f"{r} | " + " ".join(fmt(w, v, f, 6, 1) for v, f in (("reg_pos", "all"), ("reg_pos", "A0"), ("reg_pos", "A1"), ("reg_pos", "A2"),
                                                                     ("reg_amp", "all"), ("reg_amp", "T0"), ("reg_amp", "T1"), ("reg_amp", "T2")))
                  + " | " + fmt(w, "harm4", "all", 5, 1))
    L += [""] + L2
    ax.text(0, 1, "\n".join(L), va="top", family="monospace", fontsize=6.0)
    pdf.savefig(fig)
    plt.close(fig)
    for key, xl, ttl in (("mod4", "t_seed mod 4 ns", "phi_seed vs the sampling phase t_seed mod 4 ns (the 4 ns FADC period)"),
                         ("amp", "seed h_a [ADC]", "phi_seed vs seed amplitude h_a"), ("pos", "t_seed [ns]", "phi_seed vs t_seed window position (2 ns bins)")):
        fig, axs = plt.subplots(4, 4, figsize=(11, 8.5), sharey=True)
        for a, (r, ex) in zip(axs.ravel(), extra_by.items()):
            if key not in ex["curves"]:
                continue
            xc, st = ex["curves"][key]
            mu = np.array([q[0] * 1e3 for q in st])
            er = np.array([q[1] * 1e3 for q in st])
            a.errorbar(xc, mu, er, fmt="-o", ms=2, lw=0.8)
            if key == "amp":
                a.set_xscale("log")
                a.set_xticks([100, 300, 1000, 3000])
                a.set_xticklabels(["100", "300", "1000", "3000"])
                a.minorticks_off()
            a.axhline(0, color="0.7", lw=0.5)
            a.set_title(f"run {r}", fontsize=7)
            a.tick_params(labelsize=6)
        fig.suptitle(f"{ttl}; circular mean of phi (module-recentred), ps", fontsize=8)
        fig.supxlabel(xl, fontsize=7)
        pdf.savefig(fig)
        plt.close(fig)
    fig = plt.figure(figsize=(11, 8.5))
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.92])
    ax.axis("off")
    ax.set_title("S1 walk diagnostic, must-report and flagged modules per run: regression slopes with the 4 ns harmonics (pos ps/ns, amp ps/decade)", fontsize=8.5)
    L = ["run   module   reg pos all    |A0           |A1           |A2           | reg amp all   |T0           |T1           |T2"]
    for r, ex in extra_by.items():
        for nm in ex["modules"]:
            w = [q for q in ex["walk"] if q["scope"] == nm]
            L.append(f"{r}  {nm:6s}  " + " ".join(fmt(w, v, f, 6, 1) for v, f in (("reg_pos", "all"), ("reg_pos", "A0"), ("reg_pos", "A1"), ("reg_pos", "A2"),
                                                                                  ("reg_amp", "all"), ("reg_amp", "T0"), ("reg_amp", "T1"), ("reg_amp", "T2"))))
    n_per = 58
    for k0 in range(0, len(L) - 1, n_per):
        if k0:
            pdf.savefig(fig)
            plt.close(fig)
            fig = plt.figure(figsize=(11, 8.5))
            ax = fig.add_axes([0.02, 0.02, 0.96, 0.92])
            ax.axis("off")
        ax.text(0, 1, "\n".join([L[0]] + L[1 + k0:1 + k0 + n_per]), va="top", family="monospace", fontsize=5.5)
    pdf.savefig(fig)
    plt.close(fig)


def report(runs, tag):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    flagged, n_any = choose_flagged(tag, runs)
    flagged_t, n_any_t = choose_flagged(tag, runs, "tcal")
    rows, extra_by = merge_rows(tag, runs, flagged, flagged_t)
    hdr = header(runs)
    p = write_tsv(rows, tag, hdr)
    wr = [dict(q) for r in extra_by for q in extra_by[r]["walk"]]
    wp = os.path.join(C.HERE, f"ts_S1_walk_{C.STAMP}{tag}.tsv")
    cols = ("run", "scope", "vary", "fixed", "slope", "err", "unit", "n_bins", "n", "mu", "nb")
    with open(wp, "w") as fh:
        fh.write("# ts_s1_cluster_rf_states.py walk diagnostic; phi_seed raw, module-recentred on its circular mean; pos = t_seed in 5 ns bins over 130-190 ns "
                 "(bins with >= 50 clusters); amp = h_a bins 100-300, 300-1000, >= 1000 vs log10 A (ps/decade); fixed = held-fixed bin (A0-A2 h_a bins, T0-T2 position terciles); "
                 "partial_* = OLS of phi on position and log10 A (|phi_c| <= 1 ns); reg_* = the same plus the 4 ns and 2 ns harmonics of t_seed mod 4 ns (mu column: harmonic amplitudes in ps); harm4 = first-harmonic amplitude alone; mu = bin means in ps, nb = bin counts\n")
        fh.write("\t".join(cols) + "\n")
        for q in wr:
            fh.write("\t".join(("%.3f" % q[c]) if isinstance(q[c], float) else str(q[c]) for c in cols) + "\n")
    cache = {}

    def tab_of(r):
        if r not in cache:
            cache.clear()
            cache[r] = C.clusters(r)
        return cache[r]

    pdfp = os.path.join(C.HERE, f"ts_S1_cluster_rf_states_{C.STAMP}{tag}.pdf")
    with PdfPages(pdfp) as pdf:
        counts_page(rows, pdf, plt)
        must_pages(tab_of, rows, extra_by, pdf, plt, runs, "raw")
        must_pages(tab_of, rows, extra_by, pdf, plt, runs, "tcal")
        flagged_pages(tab_of, rows, extra_by, flagged, pdf, plt, "raw")
        flagged_pages(tab_of, rows, extra_by, flagged_t, pdf, plt, "tcal")
        map_pages(tab_of, rows, pdf, plt)
        if extra_by:
            walk_pages(extra_by, pdf, plt)
    print("wrote", p, wp, pdfp, "flagged", len(flagged), "multi-state module-runs (any d, raw, uncapped) per run type", n_any,
          "flagged_tcal", len(flagged_t), n_any_t)
    return rows, flagged, n_any


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", nargs="?", default="all", choices=("clusters", "fit", "extra", "report", "all"))
    ap.add_argument("--parallel", type=int, default=8)
    ap.add_argument("--runs", type=int, nargs="*", default=C.RUNS)
    ap.add_argument("--modules", nargs="*", default=None)
    a = ap.parse_args()
    tag = tag_of(a.modules)
    import multiprocessing as mp

    def pmap(fn, jobs):
        with mp.get_context("spawn").Pool(min(a.parallel, len(jobs))) as pool:
            for s in pool.imap_unordered(fn, jobs):
                print(s, flush=True)

    t0 = time.monotonic()
    if a.stage in ("clusters", "fit", "all"):
        todo = [r for r in a.runs if not os.path.exists(C.clusters_path(r))]
        if todo:
            pmap(_build, todo)
            print(f"[clusters] wall {time.monotonic() - t0:.0f} s", flush=True)
    if a.stage in ("fit", "all"):
        t1 = time.monotonic()
        pmap(fit_run, [(r, a.modules, tag) for r in a.runs])
        print(f"[fit] wall {time.monotonic() - t1:.0f} s", flush=True)
    if a.stage in ("extra", "all"):
        t1 = time.monotonic()
        flagged, n_any = choose_flagged(tag, a.runs)
        flagged_t, n_any_t = choose_flagged(tag, a.runs, "tcal")
        must = C.must_report()
        jobs = []
        for r in a.runs:
            ms = list(dict.fromkeys(must + sorted(m for (rr, m) in flagged | flagged_t if rr == r)))
            if a.modules:
                ms = [m for m in ms if m in a.modules]
            jobs.append((r, ms, tag))
        print(f"[extra] flagged (raw) {len(flagged)} module-runs, multi-state any-d per run type {n_any}; flagged_tcal {len(flagged_t)}, {n_any_t}", flush=True)
        pmap(extra_run, jobs)
        print(f"[extra] wall {time.monotonic() - t1:.0f} s", flush=True)
    if a.stage in ("report", "all"):
        report(a.runs, tag)
    print(f"total wall {time.monotonic() - t0:.0f} s")


def _build(run):
    C.build_clusters(run)
    return f"[clusters] run {run} done"


if __name__ == "__main__":
    main()
