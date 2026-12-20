#!/usr/bin/env python3
"""le2_gain_consistency.py -- L2 of plan_low_energy_reco_20261121: cross-energy gain consistency of the PbWO4 modules (2026-11-21).

    source setup_env.sh; MPLBACKEND=Agg python3 waveform_analysis/pileup_analysis/low_energy/le2_gain_consistency.py [--selftest]

G_m(E_beam) = factor_m (calibration JSON of the run, calib_resolve.resolve_calib) x g_m (WA/energy_resolution/<RT>/gains.tsv, moller = 0 and nonlinear = 0
rows), per run, then averaged over the run list with weights 1/sigma_G^2 (sigma_G = factor sigma_g).  Run lists are the plan's D10 lists
(24590, 24603 | 25228, 25257 | 24698, 24911); run 24937 never enters; the 2.24 table also holds 25260, 25299, 25320, which are not used.
R_m = G_m(0.73) / G_m(3.49) and G_m(2.24) / G_m(3.49), normalised to their PbWO4 median (the common offset is recorded, not judged).
Second column: the factors multiplied by the nonlinearity correction the clusterer applies (HyCalCluster.cpp:458-469),
1 / (1 + nl1 d + nl2 d^2), d = (E_beam - base_energy) / 1000 [GeV], from each run's own calibration file.
Output: LE/L2_gain_consistency_20261121.{pdf,tsv} (verdict page first); TSV layout `table run_type key quantity value value_err n`.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = Path(__file__).resolve().parent
WA = HERE.parents[1]
PYS = WA.parent
sys.path.insert(0, str(WA))
sys.path.insert(0, str(PYS))
sys.path.insert(0, str(HERE))

import energy_resolution_benchmark as BM              # noqa: E402  module_regions, REGION_NAMES
from calib_resolve import resolve_calib, DB_DIR       # noqa: E402

try:                                                  # le_common is written by the L1 worker; local fallbacks below
    import le_common as LC
    HAVE_LC = True
except Exception:                                     # pragma: no cover
    LC = None
    HAVE_LC = False

STAMP = "20261121"
RUNS = {"0p73GeV_H2": [24590, 24603], "2p24GeV_H2": [25228, 25257], "3p49GeV_H2": [24698, 24911]}   # D10
EBEAM = {"0p73GeV_H2": 728.9, "2p24GeV_H2": 2239.5, "3p49GeV_H2": 3488.4}                            # MeV, elastic-peak energies of step3
TAGS = {"raw": (False, None, True), "nl": (True, None, True), "raw_data": (False, 0.5, True), "raw_unnorm": (False, None, False)}   # tag: (nl correction, max prior_frac, per-run median normalisation)
RATIOS = (("R_0p73_3p49", "0p73GeV_H2"), ("R_2p24_3p49", "2p24GeV_H2"))
DEN = "3p49GeV_H2"
EXCLUDE_RUNS = {24937}
RINGS = BM.REGION_NAMES[:5]                           # I1 I2 I3 M O
EXTRA = BM.REGION_NAMES[5:]                           # H T (reported separately)
WATCH = ("W335", "W613", "W307", "W457", "W398")
MEDIAN_TOL = 0.01
CHI2_MAX = 2.0
JOINT_SLOPE = (0.1, 0.3)                              # %/GeV, step3 fit_summary joint a
COL = {"I1": "#0072B2", "I2": "#56B4E9", "I3": "#009E73", "M": "#E69F00", "O": "#CC79A7", "H": "#555555", "T": "#D55E00"}


def wilson(k, n, z=1.0):
    """(p, lo, hi) Wilson interval (68 % for z = 1)."""
    if HAVE_LC and hasattr(LC, "wilson"):
        return LC.wilson(k, n)
    if n == 0:
        return float("nan"), float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def out_path(stem):
    """namedtuple (pdf, tsv) of LE/<stem>_20261121.*"""
    if HAVE_LC and hasattr(LC, "out_path"):
        return LC.out_path(stem)
    from collections import namedtuple
    return namedtuple("OutPath", "pdf tsv")(HERE / f"{stem}_{STAMP}.pdf", HERE / f"{stem}_{STAMP}.tsv")


# ---- inputs -------------------------------------------------------------------------------------------------------------------------

def load_calib(run):
    """{name: (factor, nl1, nl2, base_energy)} of the calibration file runinfo assigns to the run, and its file name."""
    path = resolve_calib(run)
    d = {m["name"]: (float(m.get("factor", 0.0)), float(m.get("nl1", 0.0)), float(m.get("nl2", 0.0)), float(m.get("base_energy", 0.0)))
         for m in json.load(open(path))}
    return d, Path(path).name


def load_gains(rt, runs):
    """{run: {name: (g, sigma_g, prior_frac)}} from gains.tsv rows with moller = 0 and nonlinear = 0 of the requested runs."""
    out = {r: {} for r in runs}
    with open(WA / "energy_resolution" / rt / "gains.tsv") as fh:
        head = fh.readline().split()
        ix = {h: i for i, h in enumerate(head)}
        for line in fh:
            f = line.split()
            if int(f[ix["moller"]]) != 0 or int(f[ix["nonlinear"]]) != 0:
                continue
            r = int(f[ix["run"]])
            if r in runs and r not in EXCLUDE_RUNS:
                out[r][f[ix["module"]]] = (float(f[ix["g"]]), float(f[ix["sigma_g"]]), float(f[ix["prior_frac"]]))
    return out


def geometry():
    """PbWO4 module arrays from hycal_map.json, ordered by W number, and the BM.module_regions code (index into REGION_NAMES)."""
    d = [m for m in json.load(open(Path(DB_DIR) / "hycal_map.json"))]
    names = np.array([m["n"] for m in d])
    g = lambda k: np.array([m["geo"][k] for m in d], float)
    geo = dict(x=g("x"), y=g("y"), row=g("row").astype(int) - 1, col=g("col").astype(int) - 1,   # BM rows/columns are 0-based
               pwo4=np.array([m["t"] == "PbWO4" for m in d]), name=names)
    keep = geo["pwo4"]
    code = BM.module_regions(geo)
    idx = np.flatnonzero(keep)
    idx = idx[np.argsort([int(names[i][1:]) for i in idx])]
    return {k: v[idx] for k, v in geo.items()} | {"code": code[idx], "r": np.hypot(geo["x"], geo["y"])[idx]}


def run_G(rt, r, gains, cal, nl=False, bad=(), runnorm=True):
    """{name: (G, sigma_G)} of one run: factor x g (x nonlinearity correction at EBEAM[rt]), modules in bad dropped; with runnorm the run's
    own PbWO4 median of G is divided out (G and sigma_G), which removes each run's common scale before any averaging."""
    out = {}
    for nm, (g, sg, _) in gains[r].items():
        if nm in bad:
            continue
        f, nl1, nl2, base = cal.get(nm, (0.0, 0.0, 0.0, 0.0))
        if not (f > 0 and g > 0 and sg > 0 and np.isfinite(g) and np.isfinite(sg)):
            continue
        c = 1.0
        if nl:
            dg = (EBEAM[rt] - base) / 1000.0
            c = 1.0 / (1.0 + nl1 * dg + nl2 * dg * dg)
        out[nm] = (f * g * c, f * sg * c)
    if runnorm and out:
        med = float(np.median([v[0] for v in out.values()]))
        out = {nm: (G / med, sG / med) for nm, (G, sG) in out.items()}
    return out


def effective_G(rt, runs, nl=False, pmax=None, runnorm=True):
    """{name: (G, sigma_G)} run-averaged (weights 1/sigma_G^2) of run_G;
    with pmax, modules whose prior_frac exceeds pmax in any run are dropped (gain set by the prior, not by the data);
    also the list of (run, calibration file, n modules)."""
    gains = load_gains(rt, runs)
    bad = {nm for r in runs for nm, v in gains[r].items() if pmax is not None and v[2] > pmax}
    num, den, info = {}, {}, []
    for r in runs:
        cal, fname = load_calib(r)
        gr = run_G(rt, r, gains, cal, nl, bad, runnorm)
        for nm, (G, sG) in gr.items():
            w = 1.0 / sG ** 2
            num[nm] = num.get(nm, 0.0) + w * G
            den[nm] = den.get(nm, 0.0) + w
        info.append((r, fname, len(gr)))
    return {nm: (num[nm] / den[nm], den[nm] ** -0.5) for nm in num}, info


def prior_max(rt):
    """{name: max prior_frac over the run list of rt}."""
    gains = load_gains(rt, RUNS[rt])
    return {nm: max(gains[r][nm][2] for r in RUNS[rt] if nm in gains[r]) for r in RUNS[rt] for nm in gains[r]}


def runpair_baseline(rt, geo, pmax=0.5):
    """Same-energy baseline: R = G(run a) / G(run b) of the two runs of rt (each run's G normalised to its own median), data-constrained
    modules only (prior_frac <= pmax in both runs); ring_table of the normalised ratio and n."""
    runs = RUNS[rt]
    gains = load_gains(rt, runs)
    bad = {nm for r in runs for nm, v in gains[r].items() if v[2] > pmax}
    G = [run_G(rt, r, gains, load_calib(r)[0], False, bad, True) for r in runs]
    R, s, ok = ratio_table(G[0], G[1], list(geo["name"]))
    Rn, sn, _ = normalise(R, s, ok)
    return ring_table(Rn, sn, geo["code"], ok)


def pair_arrays(rt, geo, tag):
    """(R, sigma_R, ok) of the two runs of rt, built with the settings of tag (nl correction, prior cut, per-run normalisation), unnormalised ratio."""
    nl, pmax, rn = TAGS[tag]
    runs = RUNS[rt]
    gains = load_gains(rt, runs)
    bad = {nm for r in runs for nm, v in gains[r].items() if pmax is not None and v[2] > pmax}
    G = [run_G(rt, r, gains, load_calib(r)[0], nl, bad, rn) for r in runs]
    return ratio_table(G[0], G[1], list(geo["name"]))


def _mad_boot(x, rng, nb):
    idx = rng.integers(0, len(x), (nb, len(x)))
    xs = x[idx]
    return np.median(np.abs(xs - np.median(xs, axis=1, keepdims=True)), axis=1)


def bound_tables(geo, res, nb=2000, seed=20261219):
    """Per (ratio, tag, ring): scatter beyond the same-population run-pair baseline and the error-model-scaled sigma_R.
    Population = modules of the cross-energy ratio of that tag that also have both run-pair ratios (same tag settings), per ring.
    MAD_cross^2 - noise^2 with noise^2 = (MAD_pairA^2 + MAD_pairB^2) / 4 (= MAD_pair^2 / 2 for equal pairs): each pair ratio of two runs has
    variance 2 sigma^2, each run-averaged energy has sigma^2 / 2.  MADs are raw (unscaled); the sigma-equivalent is 1.4826 x.
    sigma_R scaled by k = sqrt(mean baseline chi2/ndf of the two pairs).  Uncertainties: bootstrap over modules (std), seeded."""
    code = geo["code"]
    out = {}
    for tag in TAGS:
        P = {rt: pair_arrays(rt, geo, tag) for rt in RUNS}
        for lab, rt in RATIOS:
            d = res[(lab, tag)]
            pops = {}
            ra, rb = P[rt], P[DEN]
            pop0 = d["ok"] & ra[2] & rb[2]
            rows = []
            for k, nm in enumerate(RINGS):
                rng = np.random.default_rng(seed + 100 * k)
                sel = pop0 & (code == k)
                n = int(sel.sum())
                row = dict(ring=nm, n=n, n_cross=int((d["ok"] & (code == k)).sum()))
                if n < 3:
                    rows.append(row | dict(mad_cross=np.nan, mad_pair_a=np.nan, mad_pair_b=np.nan, bound=np.nan, bound_err=np.nan, k=np.nan,
                                           chi2ndf_cross=np.nan, chi2ndf_scaled=np.nan, chi2ndf_scaled_err=np.nan, sigma_mean=np.nan,
                                           sigma_mean_scaled=np.nan, chi2ndf_pair_a=np.nan, chi2ndf_pair_b=np.nan))
                    continue
                Rc, sc = d["R"][sel], d["s"][sel]
                xa = ra[0][sel] / np.median(ra[0][sel]); sa = ra[1][sel] / np.median(ra[0][sel])
                xb = rb[0][sel] / np.median(rb[0][sel]); sb = rb[1][sel] / np.median(rb[0][sel])
                mc, ma, mb = mad(Rc), mad(xa), mad(xb)
                f = lambda c, a_, b_: np.sqrt(np.maximum(0.0, c ** 2 - (a_ ** 2 + b_ ** 2) / 4.0))
                bs = f(_mad_boot(Rc, rng, nb), _mad_boot(xa, rng, nb), _mad_boot(xb, rng, nb))
                ca = const_chi2(xa, sa)
                cb = const_chi2(xb, sb)
                cc = const_chi2(Rc, sc)
                ka2 = 0.5 * (ca[2] / ca[3] + cb[2] / cb[3])
                c2 = cc[2] / cc[3]
                bc = []
                for _ in range(min(nb, 500)):
                    i = rng.integers(0, n, n); j = rng.integers(0, n, n); l = rng.integers(0, n, n)
                    a_, b_, c_ = const_chi2(xa[j], sa[j]), const_chi2(xb[l], sb[l]), const_chi2(Rc[i], sc[i])
                    bc.append((c_[2] / c_[3]) / (0.5 * (a_[2] / a_[3] + b_[2] / b_[3])))
                rows.append(row | dict(mad_cross=mc, mad_pair_a=ma, mad_pair_b=mb, bound=float(f(mc, ma, mb)), bound_err=float(np.std(bs)),
                                       k=float(np.sqrt(ka2)), chi2ndf_cross=c2, chi2ndf_scaled=c2 / ka2, chi2ndf_scaled_err=float(np.std(bc)),
                                       sigma_mean=float(np.mean(sc)), sigma_mean_scaled=float(np.mean(sc) * np.sqrt(ka2)),
                                       chi2ndf_pair_a=ca[2] / ca[3], chi2ndf_pair_b=cb[2] / cb[3]))
            out[(lab, tag)] = rows
    return out


# ---- statistics ---------------------------------------------------------------------------------------------------------------------

def ratio_table(Gn, Gd, names):
    """(R, sigma_R, ok) arrays over names; R = Gn / Gd, sigma_R / R = sigma_Gn/Gn (+) sigma_Gd/Gd, nan where a module is missing."""
    R = np.full(len(names), np.nan)
    s = np.full(len(names), np.nan)
    for i, nm in enumerate(names):
        if nm in Gn and nm in Gd:
            R[i] = Gn[nm][0] / Gd[nm][0]
            s[i] = R[i] * np.hypot(Gn[nm][1] / Gn[nm][0], Gd[nm][1] / Gd[nm][0])
    return R, s, np.isfinite(R)


def normalise(R, s, ok):
    """(R / median, s / median, median) over the finite entries (PbWO4 only by construction)."""
    med = float(np.median(R[ok]))
    return R / med, s / med, med


def mad(x):
    """Raw median absolute deviation (not scaled to sigma)."""
    return float(np.median(np.abs(x - np.median(x))))


def const_chi2(R, s):
    """(weighted mean, error, chi2, ndf) of R = const."""
    w = 1.0 / s ** 2
    m = float(np.sum(w * R) / np.sum(w))
    return m, float(np.sum(w) ** -0.5), float(np.sum(w * (R - m) ** 2)), len(R) - 1


def ring_table(R, s, code, ok, regions=RINGS):
    """One row per region: n, median, MAD, weighted mean, chi2, ndf, chi2/ndf (R = const), chi2 about 1, fraction beyond 3 sigma_R of 1."""
    rows = []
    for k, nm in enumerate(BM.REGION_NAMES):
        if nm not in regions:
            continue
        sel = ok & (code == k)
        n = int(sel.sum())
        if n < 2:
            rows.append(dict(ring=nm, n=n, median=np.nan, mad=np.nan, mean=np.nan, mean_err=np.nan, chi2=np.nan, ndf=0, chi2ndf=np.nan,
                             chi2_1=np.nan, n3=0))
            continue
        m, me, c2, ndf = const_chi2(R[sel], s[sel])
        rows.append(dict(ring=nm, n=n, median=float(np.median(R[sel])), mad=mad(R[sel]), mean=m, mean_err=me, chi2=c2, ndf=ndf,
                         chi2ndf=c2 / ndf, chi2_1=float(np.sum(((R[sel] - 1) / s[sel]) ** 2)) / n,
                         n3=int((np.abs(R[sel] - 1) > 3 * s[sel]).sum())))
    return rows


def slope_fit(r, R, s):
    """Weighted straight line R = a + b r; (b [per 100 mm], error scaled by sqrt(chi2/ndf) if > 1, chi2/ndf)."""
    w = 1.0 / s ** 2
    A = np.vstack([np.ones_like(r), (r - r.mean()) / 100.0]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    p = cov @ (A.T @ (w * R))
    c2 = float(np.sum(w * (R - A @ p) ** 2)) / (len(r) - 2)
    return float(p[1]), float(np.sqrt(cov[1, 1]) * max(1.0, np.sqrt(c2))), c2


# ---- analysis -----------------------------------------------------------------------------------------------------------------------

def analyse(geo):
    names = list(geo["name"])
    res, info = {}, []
    for tag, (nl, pmax, rn) in TAGS.items():
        G = {}
        for rt, runs in RUNS.items():
            G[rt], inf = effective_G(rt, runs, nl, pmax, rn)
            if tag == "raw":
                info += [(rt, *i) for i in inf]
        for lab, rt in RATIOS:
            R0, s0, ok = ratio_table(G[rt], G[DEN], names)
            Rn, sn, med = normalise(R0, s0, ok)
            res[(lab, tag)] = dict(R=Rn, s=sn, offset=med, ok=ok, raw=R0)
    return res, info


def verdict_numbers(res, geo):
    out = {}
    for (lab, tag), d in res.items():
        R, s, ok, code = d["R"], d["s"], d["ok"], geo["code"]
        rows = ring_table(R, s, code, ok)
        rows_x = ring_table(R, s, code, ok, regions=EXTRA)
        b, be, c2 = slope_fit(geo["r"][ok], R[ok], s[ok])
        z = np.where(ok, (R - 1) / s, 0.0)
        out[(lab, tag)] = dict(rows=rows, rows_x=rows_x, slope=b, slope_err=be, slope_chi2=c2, z=z, n=int(ok.sum()),
                              med_norm=float(np.median(R[ok])), n3=int((np.abs(z) > 3).sum()), offset=d["offset"],
                              pass_med=abs(float(np.median(R[ok])) - 1.0) <= MEDIAN_TOL,
                              pass_chi2=all(r["chi2ndf"] < CHI2_MAX for r in rows if r["n"] >= 2))
    return out


# ---- outputs ------------------------------------------------------------------------------------------------------------------------

def fmt(v):
    return f"{v:.6g}" if isinstance(v, (float, np.floating)) else str(v)


def write_tsv(path, geo, res, V, info, base, bnd):
    L = []
    add = lambda t, rt, k, q, v, e=float("nan"), n="": L.append((t, rt, k, q, v, e, n))
    for rt, r, f, n in info:
        add("runs", rt, str(r), "n_modules", n, float("nan"), n)
        add("runs", rt, str(r), "calib_file", f)
    for (lab, tag), d in res.items():
        v = V[(lab, tag)]
        t = lab + {"raw": "", "nl": "_nlcorr", "raw_data": "_dataonly", "raw_unnorm": "_unnorm"}[tag]
        add("global", t, "PbWO4", "common_offset", d["offset"], float("nan"), v["n"])
        add("global", t, "PbWO4", "median_after_norm", v["med_norm"], float("nan"), v["n"])
        add("global", t, "PbWO4", "median_within_1pct", int(v["pass_med"]), float("nan"), v["n"])
        add("global", t, "PbWO4", "slope_per100mm", v["slope"], v["slope_err"], v["n"])
        add("global", t, "PbWO4", "slope_chi2ndf", v["slope_chi2"], float("nan"), v["n"])
        p, lo, hi = wilson(v["n3"], v["n"])
        add("global", t, "PbWO4", "frac_beyond_3sigma", p, (hi - lo) / 2, v["n"])
        for tab, rows in (("ring", v["rows"]), ("ring_extra", v["rows_x"])):
            for r in rows:
                for q in ("median", "mad", "mean", "chi2", "ndf", "chi2ndf", "chi2_about_1_per_n", "n_beyond_3sigma"):
                    key = {"chi2_about_1_per_n": "chi2_1", "n_beyond_3sigma": "n3"}.get(q, q)
                    add(tab, t, r["ring"], q, r[key], r["mean_err"] if q == "mean" else float("nan"), r["n"])
        for nm_, f_ in ring_prior(geo, d, dict(RATIOS)[lab]).items():
            add("ring_prior", t, nm_, "frac_prior_dominated", f_)
        z = v["z"]
        for i in np.flatnonzero(d["ok"]):
            nm = geo["name"][i]
            if abs(z[i]) > 3 or nm in WATCH:
                add("watch" if nm in WATCH else "outlier", t, nm, "R_norm", d["R"][i], d["s"][i], 1)
                add("watch" if nm in WATCH else "outlier", t, nm, "z", z[i], float("nan"), 1)
        for nm in WATCH:
            if nm not in set(geo["name"][d["ok"]]):
                add("watch", t, nm, "R_norm", float("nan"), float("nan"), 0)
    for rt, rows in base.items():
        for r in rows:
            for q in ("median", "mad", "chi2ndf"):
                add("baseline_runpair", rt, r["ring"], q, r[q], float("nan"), r["n"])
    sfx = {"raw": "", "nl": "_nlcorr", "raw_data": "_dataonly", "raw_unnorm": "_unnorm"}
    for (lab, tag), rows in bnd.items():
        pfb = ring_prior(geo, res[(lab, tag)], dict(RATIOS)[lab])
        for r in rows:
            t = lab + sfx[tag]
            add("bound", t, r["ring"], "prior_dominated_frac", pfb.get(r["ring"], float("nan")), float("nan"), r["n"])
            add("bound", t, r["ring"], "bound_valid", int(r["n"] >= 3 and pfb.get(r["ring"], 1.0) <= 0.5), float("nan"), r["n"])
            for q in ("mad_cross", "mad_pair_a", "mad_pair_b", "chi2ndf_cross", "chi2ndf_pair_a", "chi2ndf_pair_b", "k", "sigma_mean", "sigma_mean_scaled"):
                add("bound_inputs", t, r["ring"], q, r[q], float("nan"), r["n"])
            add("bound_inputs", t, r["ring"], "n_cross_ring", r["n_cross"], float("nan"), r["n"])
            add("bound", t, r["ring"], "nonlinearity_bound_pct_MAD", 100 * r["bound"], 100 * r["bound_err"], r["n"])
            add("bound", t, r["ring"], "nonlinearity_bound_pct_sigma", 100 * 1.4826 * r["bound"], 100 * 1.4826 * r["bound_err"], r["n"])
            add("bound", t, r["ring"], "chi2ndf_cross_scaled_by_baseline", r["chi2ndf_scaled"], r["chi2ndf_scaled_err"], r["n"])
    with open(path, "w") as fh:
        fh.write("table\trun_type\tkey\tquantity\tvalue\tvalue_err\tn\n")
        for row in L:
            fh.write("\t".join(fmt(x) for x in row) + "\n")


def page_text(pdf, title, lines, fs=8.5):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.06, 0.96, title, fontsize=13, weight="bold", va="top")
    fig.text(0.06, 0.925, "\n".join(lines), fontsize=fs, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


_PM = {}


def ring_prior(geo, d, rt):
    """{ring: fraction of the used modules whose gain is prior-dominated (prior_frac > 0.5 in a used run of either energy)}."""
    for k in (rt, DEN):
        if k not in _PM:
            _PM[k] = prior_max(k)
    pd = np.array([max(_PM[rt].get(n, 1.0), _PM[DEN].get(n, 1.0)) > 0.5 for n in geo["name"]])
    return {nm: (float(pd[d["ok"] & (geo["code"] == k)].mean()) if (d["ok"] & (geo["code"] == k)).any() else float("nan"))
            for k, nm in enumerate(BM.REGION_NAMES)}


def ring_lines(rows, pf=None):
    out = [f"{'ring':4s} {'n':>4s} {'median':>8s} {'+-1%':>5s} {'MAD':>8s} {'chi2/ndf':>9s} {'chi2/n(vs1)':>11s} {'#>3sig':>6s} {'prior-dom.':>10s}"]
    for r in rows:
        f = pf.get(r["ring"], float("nan")) if pf else float("nan")
        flag = "-" if r["n"] < 2 else ("ok" if abs(r["median"] - 1) <= MEDIAN_TOL else "OUT")
        pds = "-" if not np.isfinite(f) else f"{100 * f:.0f} %" + (" *" if f > 0.5 else "")
        out.append(f"{r['ring']:4s} {r['n']:4d} {r['median']:8.4f} {flag:>5s} {r['mad']:8.4f} {r['chi2ndf']:9.2f} {r['chi2_1']:11.2f} {r['n3']:6d} {pds:>10s}")
    return out


def make_pdf(path, geo, res, V, info, base, bnd):
    names, code, r = geo["name"], geo["code"], geo["r"]
    idx = np.arange(len(names))
    TL = {"raw": "PRIMARY: factors x g, each run's G divided by its own PbWO4 median before averaging, every module of both tables",
          "nl": "second column: as primary, times the nl1/nl2 correction",
          "raw_data": "extra: as primary, data-constrained gains only (prior_frac <= 0.5 in every run)",
          "raw_unnorm": "alternative: as primary but no per-run median normalisation (G averaged as is)"}
    with PdfPages(path) as pdf:
        L = ["Acceptance (plan L2): PbWO4-wide median of each ratio within +-1 % of 1 after normalisation; chi2/ndf < 2 per ring (R = const,",
             "weighted mean per ring, ndf = n-1); modules with |R-1| > 3 sigma_R listed; the common offset is recorded, not judged.",
             "The PbWO4 median is equal to 1 by construction (R is divided by it), so that line cannot fail; per-ring medians are the test (+-1% column).",
             "CAVEAT: chi2/ndf mostly measures an underestimated error model (sigma_g is the statistical error of one run's gain fit; run-to-run",
             "scatter and the prior are not in it). It is read against the like-for-like run-pair baseline (same modules, same tag), below; the",
             "per-module nonlinearity bound is the scatter beyond that baseline, per ring.", ""]
        L2p = []
        allpass = True
        for tag in TAGS:
            T = L if tag == "raw" else L2p
            T.append("== " + TL[tag] + " ==")
            for lab, rtn in RATIOS:
                v = V[(lab, tag)]
                ok1 = v["pass_med"]
                ok2 = v["pass_chi2"]
                if tag == "raw":
                    allpass &= ok1 and ok2
                T.append(f"{lab}: n={v['n']}  common offset (median before norm) = {v['offset']:.4f}  "
                         f"median after norm = {v['med_norm']:.5f} (equal to 1 by construction)  all rings chi2/ndf<2: {'PASS' if ok2 else 'FAIL'}")
                pf = ring_prior(geo, res[(lab, tag)], rtn)
                T += ["  " + x for x in ring_lines(v["rows"], pf)]
                p, lo, hi = wilson(v["n3"], v["n"])
                T.append(f"  modules |R-1|>3 sigma_R: {v['n3']}/{v['n']} = {100 * p:.1f} % (+{100 * (hi - p):.1f} / -{100 * (p - lo):.1f}, Wilson 68 %)")
                T.append(f"  slope vs radius: {100 * v['slope']:+.3f} +- {100 * v['slope_err']:.3f} % per 100 mm (line chi2/ndf {v['slope_chi2']:.2f})")
                dE = (EBEAM[rtn] - EBEAM[DEN]) / 1000.0
                T.append(f"  common offset as slope of G vs E_beam: {100 * (v['offset'] - 1) / dE:+.2f} %/GeV over dE = {dE:+.2f} GeV "
                         f"(not judged; step3 joint a = {JOINT_SLOPE[0]:+.1f} +- {JOINT_SLOPE[1]:.1f} %/GeV)")
                for rr in v["rows_x"]:
                    T.append(f"  extra region {rr['ring']}: n={rr['n']} median={rr['median']:.4f} chi2/ndf={rr['chi2ndf']:.2f}")
                T.append("")
        L.append("== per-module nonlinearity bound per ring (modules of each cross ratio that also have both run pairs; same tag settings for ratio and pairs) ==")
        L.append("  bound = sqrt(max(0, MAD_cross^2 - (MAD_pairA^2 + MAD_pairB^2)/4)) in % (raw MAD; x1.4826 for a sigma-equivalent, in the TSV), bootstrap std over modules;")
        L.append("  k = sqrt(mean pair chi2/ndf); chi2/ndf scaled = chi2/ndf(cross) / k^2 (bootstrap std); sigma_R,scaled = k x mean sigma_R. Rings O, T: no data (tables stop at M).")
        for tag in TAGS:
            L.append(f"  [{tag}] {TL[tag].split(':')[0]}")
            for lab, rtn in RATIOS:
                pfb = ring_prior(geo, res[(lab, tag)], rtn)
                for x in bnd[(lab, tag)]:
                    if x["n"] >= 3 and pfb.get(x["ring"], 0.0) > 0.5:
                        L.append(f"    {lab:12s} {x['ring']:3s} n={x['n']:3d}  prior-dominated gains ({100 * pfb[x['ring']]:.0f} % of modules): NOT a bound "
                                 f"(computed {100 * x['bound']:.3f} +- {100 * x['bound_err']:.3f} %, MADpair={100 * x['mad_pair_a']:.3f}/{100 * x['mad_pair_b']:.3f}%)")
                        continue
                    if x["n"] < 3:
                        L.append(f"    {lab:12s} {x['ring']:3s} n={x['n']:3d} (cross ring n={x['n_cross']}): no bound (population < 3)")
                        continue
                    L.append(f"    {lab:12s} {x['ring']:3s} n={x['n']:3d}  MADcross={100 * x['mad_cross']:.3f}%  MADpair={100 * x['mad_pair_a']:.3f}/{100 * x['mad_pair_b']:.3f}%  "
                             f"BOUND={100 * x['bound']:.3f} +- {100 * x['bound_err']:.3f} %  pair chi2/ndf {x['chi2ndf_pair_a']:.1f}/{x['chi2ndf_pair_b']:.1f} k={x['k']:.2f}  "
                             f"chi2/ndf {x['chi2ndf_cross']:.1f} -> {x['chi2ndf_scaled']:.2f} +- {x['chi2ndf_scaled_err']:.2f}  sigma_R {100 * x['sigma_mean']:.3f} -> {100 * x['sigma_mean_scaled']:.3f} %")
        L.append("  k in rings I1, I2 is driven by a few outlier modules of the pair chi2 (a non-robust scale): the scaled chi2/ndf and its bootstrap error are not meaningful there; the MAD bound is the robust number.")
        L.append("  TSV rows `bound`: prior_dominated_frac and bound_valid (0 = not a bound, e.g. ring M) accompany every bound row.")
        L.append("  The older run-pair table (baseline_runpair in the TSV: data-constrained modules only, prior_frac <= 0.5) is kept for reference; it is not the comparison population of the primary tag.")
        L.append("")
        L.append("Runs (D10 lists, run 24937 never enters; 2.24 gains.tsv also holds 25260, 25299, 25320, not used; moller = 0, nonlinear = 0 rows):")
        L += [f"  {rt:11s} run {rr}  calib {f}  modules {n}" for rt, rr, f, n in info]
        page_text(pdf, f"L2 gain consistency: {'PASS' if allpass else 'FAIL'} (primary; chi2/ndf per ring)", L, fs=6.2)
        page_text(pdf, "Verdict page 2: second column and alternatives", L2p, fs=6.2)
        for tag in TAGS:
            nl = tag
            fig, ax = plt.subplots(2, 1, figsize=(8.27, 8), sharex=True, constrained_layout=True)
            for a, (lab, _) in zip(ax, RATIOS):
                d, v = res[(lab, tag)], V[(lab, tag)]
                for k, nm in enumerate(BM.REGION_NAMES):
                    s = d["ok"] & (code == k)
                    a.errorbar(idx[s], d["R"][s], d["s"][s], fmt=".", ms=3, lw=0.5, color=COL[nm], label=nm, alpha=0.8)
                for w in WATCH:
                    i = np.flatnonzero(names == w)
                    if len(i) and d["ok"][i[0]]:
                        a.annotate(w, (idx[i[0]], d["R"][i[0]]), fontsize=6, xytext=(2, 4), textcoords="offset points")
                a.axhline(1, color="k", lw=0.6)
                a.set_ylabel(f"{lab} [{tag}] / median")
                a.set_title(f"median after norm {v['med_norm']:.4f}, common offset {v['offset']:.4f}", fontsize=9)
            ax[0].legend(ncol=7, fontsize=7)
            ax[1].set_xlabel("PbWO4 module, ordered by W number")
            pdf.savefig(fig)
            plt.close(fig)
        for tag in TAGS:
            fig, axs = plt.subplots(2, 5, figsize=(11.69, 6), constrained_layout=True)
            for row, (lab, _) in enumerate(RATIOS):
                d = res[(lab, tag)]
                for k, nm in enumerate(RINGS):
                    s = d["ok"] & (code == k)
                    a = axs[row, k]
                    a.hist(d["R"][s], bins=np.linspace(0.94, 1.06, 41), color=COL[nm])
                    a.axvline(1, color="k", lw=0.6)
                    a.set_title(f"{lab} [{tag}] {nm} n={int(s.sum())}", fontsize=8)
                    a.set_xlabel("R / median", fontsize=8)
            pdf.savefig(fig)
            plt.close(fig)
        fig, ax = plt.subplots(2, 2, figsize=(11.69, 7.5), constrained_layout=True)
        for row, (lab, _) in enumerate(RATIOS):
            for col, tag in enumerate(("raw", "nl")):
                d, v = res[(lab, tag)], V[(lab, tag)]
                a = ax[row, col]
                for k, nm in enumerate(BM.REGION_NAMES):
                    s = d["ok"] & (code == k)
                    a.errorbar(r[s], d["R"][s], d["s"][s], fmt=".", ms=3, lw=0.5, color=COL[nm], alpha=0.8)
                ok = d["ok"]
                rr = np.linspace(r[ok].min(), r[ok].max(), 2)
                w = 1 / d["s"][ok] ** 2
                a0 = np.sum(w * d["R"][ok]) / np.sum(w)
                b = v["slope"] / 100.0
                a.plot(rr, np.sum(w * (d["R"][ok] - b * (r[ok] - r[ok].mean())) ) / np.sum(w) + b * (rr - r[ok].mean()), "k-", lw=1)
                a.axhline(1, color="gray", lw=0.5)
                a.set_title(f"{lab} [{tag}]: slope {100 * v['slope']:+.3f} +- {100 * v['slope_err']:.3f} %/100 mm", fontsize=9)
                a.set_xlabel("module radius [mm]")
                a.set_ylabel("R / median")
        pdf.savefig(fig)
        plt.close(fig)
        L = []
        for tag in TAGS:
            for lab, _ in RATIOS:
                d, v = res[(lab, tag)], V[(lab, tag)]
                L.append(f"{lab} [{tag}]: modules |R-1| > 3 sigma_R ({v['n3']}), largest |z| first (max 25), and the watch list")
                o = [i for i in np.flatnonzero(d["ok"]) if abs(v["z"][i]) > 3]
                o = sorted(o, key=lambda i: -abs(v["z"][i]))[:25]
                for i in o:
                    L.append(f"  {names[i]:5s} {BM.REGION_NAMES[code[i]]:2s} R={d['R'][i]:.4f} +- {d['s'][i]:.4f}  z={v['z'][i]:+.1f}")
                for w in WATCH:
                    i = np.flatnonzero(names == w)
                    if len(i) and d["ok"][i[0]]:
                        i = i[0]
                        L.append(f"  [watch] {w:5s} {BM.REGION_NAMES[code[i]]:2s} R={d['R'][i]:.4f} +- {d['s'][i]:.4f}  z={v['z'][i]:+.1f}")
                    else:
                        L.append(f"  [watch] {w:5s} not in both tables")
                L.append("")
        page_text(pdf, "Outliers and watch list", L, fs=6.5)


# ---- self test ----------------------------------------------------------------------------------------------------------------------

def selftest():
    t0 = time.time()
    geo = geometry()
    names = list(geo["name"])
    G, _ = effective_G("3p49GeV_H2", RUNS["3p49GeV_H2"])
    R, s, ok = ratio_table(G, G, names)                                       # ratio_identity
    assert ok.sum() > 400 and np.all(np.abs(R[ok] - 1) < 1e-12), "ratio_identity"
    Ga, _ = effective_G("0p73GeV_H2", RUNS["0p73GeV_H2"])
    R, s, ok = ratio_table(Ga, G, names)                                      # median_norm
    Rn, sn, med = normalise(R, s, ok)
    assert abs(np.median(Rn[ok]) - 1) < 1e-9, "median_norm"
    rows = ring_table(Rn, sn, geo["code"], ok)                                # ring_table
    assert [r["ring"] for r in rows] == list(RINGS) and len(rows) == 5, "ring_table rows"
    for r in rows:
        assert "n" in r and (r["n"] < 2 or all(np.isfinite(r[k]) for k in ("median", "mad", "chi2ndf"))), f"ring_table {r}"   # ring O may be empty (inner scan)
    assert sum(r["n"] >= 2 for r in rows) >= 3, "ring_table populated rings"
    assert geo["pwo4"].all() and not any(n.startswith("G") for n in names), "PbWO4 only"
    print(f"selftest OK ({time.time() - t0:.1f} s): ratio_identity, median_norm, ring_table (n = {[r['n'] for r in rows]})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    t0 = time.time()
    geo = geometry()
    res, info = analyse(geo)
    V = verdict_numbers(res, geo)
    base = {rt: runpair_baseline(rt, geo) for rt in RUNS}
    bnd = bound_tables(geo, res)
    p = out_path("L2_gain_consistency")
    write_tsv(p.tsv, geo, res, V, info, base, bnd)
    make_pdf(p.pdf, geo, res, V, info, base, bnd)
    print(f"wrote {p.pdf.name}/{p.tsv.name}  ({time.time() - t0:.1f} s; le_common {'used' if HAVE_LC else 'absent, local helpers'})")
    for (lab, tag), v in V.items():
        print(lab, tag, f"offset {v['offset']:.4f} median {v['med_norm']:.5f} slope {100 * v['slope']:+.3f}+-{100 * v['slope_err']:.3f} %/100mm",
              "chi2/ndf", [round(r["chi2ndf"], 2) for r in v["rows"]], "n3", v["n3"])


if __name__ == "__main__":
    main()
