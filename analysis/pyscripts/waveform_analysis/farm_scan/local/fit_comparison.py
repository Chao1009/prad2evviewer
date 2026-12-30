#!/usr/bin/env python3
"""fit_comparison.py -- Crystal Ball vs iterated Gaussian +-2 sigma on the same out-of-sample energy spectra, one PDF per run type (package F5).

Inputs : as module_spectra.py (--in-dir tables with the run set in the header, --tree the fetched run tree); the histograms are re-summed the same way
         (module_spectra.load_inputs -> fit_energy.job_merged).  Fits are NOT re-implemented: cb = energy_resolution_benchmark.cb_single (via
         module_spectra.energy_fit method cb, window [mu0 - win, mu0 + win/2], win = max(400 kS, 12 bins)), gauss2s = fit_energy.gauss2s.
Pages  : 1 cover (fit definitions, counts of modules moved > thr sigma, medians, ordering); 2-3 the run-summed POOL spectrum hist_pool_oos (the Table 21
         histogram, axis x = E - E', E' = mean split E') on linear and log y with both fits, shaded windows, numbers; 4 pool resolution per split
         (Table 21 split rows: res_cb_oos, res_g2_oos) with the per-run refits of the run-summed pool histogram; then 4 x 6 per-module panels (modules
         with e-p events, hist_mod_oos), both fits and both windows in each, ordered by |res_g2 - res_cb| / sigma_diff descending, then module number.
Pool CB : seeded at the fixed-window Gaussian peak (BM.gauss_fixed) as BM.fit_path does, single Crystal Ball.  Table 21 itself uses the two-peak CB (elastic +
         Moller) on the per-split pool; the two-peak needs the per-cluster geometry, which the summed histogram does not carry, so the single CB is shown.
         The Table 21 numbers (mean +- SE over the splits) and BM.gauss_2sigma (seeded from the fixed-window Gaussian (as BM.fit_path)) on the summed histogram are listed for reference.
Difference: d = res_g2 - res_cb, sigma_d = sqrt(err_cb^2 + err_g2^2) from the curve_fit covariances (the fits share the data, so this overstates sigma_d
         when the errors are correlated: a conservative marker); NaN errors are dropped; both NaN -> undefined (listed last, no marker).
Markers: orange frame + title "d=+x.xs" when |d| > thr sigma_d (--thr, default 3); red text "G2 nonconv / few" and a dashed red frame when the Gaussian is
         flagged; "CB fail" when the Crystal Ball failed.
Usage  : fit_comparison.py --rt 2p24GeV_H2 --in-dir out/local_pass1_20261219_2p24GeV_H2_56runs [--tree out/pass1_20261219] [--date 20261230] [--only W1,W2]
"""
from __future__ import annotations

import argparse
import math
import sys
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402
import fit_energy  # noqa: E402
import module_spectra as ms  # noqa: E402

C_DATA, C_CB, C_G2, C_FLAG, C_BAD = "#1f77b4", "#d95f02", "#1b9e77", "#ff7f00", "#d62728"
THR = 3.0


# ---------------------------------------------------------------------------------------------------------------- fits
def _fmt(r: dict) -> str:
    if r["status"] in ("ok", "nonconv") and math.isfinite(r["res"]):
        return f"{r['res']:.2f}+-{r['res_err']:.2f} % chi2/ndf {r['chi2']:.1f}/{r['ndf']}"
    return "failed"


def diff_sigma(cb: dict, g2: dict) -> tuple[float, float]:
    """(d = res_g2 - res_cb, d / sigma_d); NaN when a fit has no finite res or both errors are NaN."""
    d = g2["res"] - cb["res"]
    errs = [e for e in (cb["res_err"], g2["res_err"]) if math.isfinite(e)]
    if not math.isfinite(d) or not errs:
        return d, fc.NAN
    return d, d / math.sqrt(sum(e * e for e in errs))


def compare_modules(emod: dict, idx, thr: float = THR) -> list[dict]:
    """Both fits of every module of idx on hist_mod_oos, with d, d/sigma_d, flags, sorted by |d/sigma_d| descending (undefined last), then module number."""
    rows = []
    for j in idx:
        cb, g2 = ms.energy_fit(emod, j, method="cb"), ms.energy_fit(emod, j, method="gauss2s")
        d, z = diff_sigma(cb, g2)
        rows.append(dict(module=cb["module"], cb=cb, g2=g2, d=d, z=z, differ=math.isfinite(z) and abs(z) > thr,
                         g2_flag=g2["status"] if g2["status"] in ("nonconv", "fail") else "", cb_fail=cb["status"] == "fail"))
    num = lambda r: int(r["module"][1:])   # noqa: E731
    rows.sort(key=lambda r: (not math.isfinite(r["z"]), -abs(r["z"]) if math.isfinite(r["z"]) else 0.0, num(r)))
    return rows


def pool_fits(hist: np.ndarray, edges: np.ndarray, kS: float, eprime: float) -> dict:
    """Both fits of the pool histogram (axis x = E - E'): cb (seed BM.gauss_fixed), g2 (fit_energy.gauss2s), ref (BM.gauss_2sigma from the fixed-window Gaussian)."""
    BM = fc.analysis()[2]
    edges = np.asarray(edges, float)
    c, bw = 0.5 * (edges[:-1] + edges[1:]), float(edges[1] - edges[0])
    y = np.asarray(hist, float)
    mod = dict(modules=np.array(["Wpool"]), ep_mod=np.array([eprime]), edges_mod=edges, hist_pool=y[None, :], n_pool_mod=np.array([int(y.sum())]),
               kS=np.array(kS))
    mu_f, sig_f = BM.gauss_fixed(c, y, edges[0], edges[-1], bw, kS)
    cb = ms.energy_fit(mod, 0, key="hist_pool", method="cb", mu0=mu_f if math.isfinite(mu_f) else 0.0)
    g2 = ms.energy_fit(mod, 0, key="hist_pool", method="gauss2s")
    m2, s2 = BM.gauss_2sigma(c, y, mu_f, sig_f)      # as BM.fit_path: seeded from the fixed-window Gaussian
    ref = 100.0 * s2 / (eprime + m2) if math.isfinite(m2) and math.isfinite(s2) else fc.NAN
    return dict(cb=cb, g2=g2, ref=ref, seed=mu_f, c=c, y=y, edges=edges, eprime=eprime, N=int(y.sum()))


# ---------------------------------------------------------------------------------------------------------------- pages
def _overlay(ax, r: dict, colour: str, label: str | None = None, lw=1.0):
    if r["curve"] is not None:
        ax.plot(*r["curve"], color=colour, lw=lw, label=label)
    if r["window"] is not None:
        ax.axvspan(*r["window"], color=colour, alpha=0.10, lw=0)


def pool_page(pdf, p: dict, t21: dict, rt_name: str, log: bool):
    fig, ax = plt.subplots(figsize=(11.69, 8.27))
    ax.errorbar(p["c"], p["y"], yerr=np.sqrt(np.maximum(p["y"], 1.0)), fmt="o", ms=2.5, lw=0.6, color=C_DATA, label=f"pool out-of-sample, N = {p['N']}")
    cb, g2 = p["cb"], p["g2"]
    _overlay(ax, cb, C_CB, f"Crystal Ball (single, window [-win,+win/2] from seed {p['seed']:.1f} MeV):\n  sigma/mu = {_fmt(cb)}")
    _overlay(ax, g2, C_G2, f"Gaussian +-2 sigma (iterated, {g2['iters']} it, {g2['status']}):\n  sigma/mu = {_fmt(g2)}")
    ref = (f"BM.gauss_2sigma seeded from the fixed-window Gaussian (as BM.fit_path), same histogram: {p['ref']:.3f} %\n"
           f"Table 21 res_g2_oos (mean +- SE over splits): {t21.get('g2', fc.NAN):.3f} +- {t21.get('g2_se', fc.NAN):.3f} %\n"
           f"Table 21 res_cb_oos (two-peak CB, mean +- SE): {t21.get('cb', fc.NAN):.3f} +- {t21.get('cb_se', fc.NAN):.3f} %")
    ax.plot([], [], " ", label=ref)
    mu, s = (cb["mu"] if math.isfinite(cb["mu"]) else 0.0), (cb["sigma"] if math.isfinite(cb["sigma"]) else 40.0)
    ax.set_xlim(max(p["edges"][0], mu - 14 * s), min(p["edges"][-1], mu + 8 * s))
    if log:
        ax.set_yscale("log")
        ax.set_ylim(max(0.5, 0.3 * float(p["y"][p["y"] > 0].min()) if (p["y"] > 0).any() else 0.5), float(p["y"].max()) * 3)
    else:
        ax.set_ylim(0, float(p["y"].max()) * 1.08)
    ax.set_xlabel("x = E - E' (MeV), E' = mean split E' = %.1f MeV" % p["eprime"])
    ax.set_ylabel("clusters / bin")
    ax.set_title(f"{rt_name} pool spectrum (run-summed, out of sample, Table 21 histogram), {'log' if log else 'linear'} y; shaded = fitted windows")
    ax.legend(loc="upper left", fontsize=8, frameon=True)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def split_page(pdf, splits: list[dict], per_run: list[dict], t21: dict, rt_name: str):
    fig, ax = plt.subplots(figsize=(11.69, 8.27))
    i = np.arange(len(splits))
    ax.plot(i, [s["res_cb_oos"] for s in splits], ".", ms=3, color=C_CB, label="Crystal Ball, per split (Table 21 res_cb_oos)")
    ax.plot(i, [s["res_g2_oos"] for s in splits], ".", ms=3, color=C_G2, label="Gaussian +-2 sigma, per split (Table 21 res_g2_oos, BM.gauss_2sigma, fixed-window seed)")
    if per_run:
        for key, col, mk, nm in (("cb", C_CB, "s", "single CB"), ("g2", C_G2, "D", "fit_energy.gauss2s")):
            x = [q["i"] for q in per_run]
            ax.errorbar(x, [q[key]["res"] for q in per_run], yerr=[q[key]["res_err"] if math.isfinite(q[key]["res_err"]) else 0 for q in per_run], fmt=mk,
                        ms=4, mfc="none", color=col, lw=0.5, alpha=0.6, label=f"{nm}, refit of each run's pool histogram")
    for key, col in (("cb", C_CB), ("g2", C_G2)):
        v = t21.get(key, fc.NAN)
        if math.isfinite(v):
            ax.axhline(v, color=col, lw=0.6, ls="--")
    ax.set_xlabel("split index (run order, then split within run)")
    ax.set_ylabel("pool sigma/mu (%)")
    ax.set_title(f"{rt_name} pool resolution per split, out of sample (dashed = Table 21 mean over splits)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def draw_both(ax, row: dict, watch: bool):
    cb, g2 = row["cb"], row["g2"]
    ax.tick_params(labelsize=5, length=2, pad=1)
    ttl = f"{cb['module']} N={cb['N']}"
    if math.isfinite(row["z"]):
        ttl += f" d={row['d']:+.2f}({row['z']:+.1f}s)"
    ax.set_title(ttl, fontsize=6, pad=2, color=C_FLAG if row["differ"] else (ms.C_WATCH if watch else "k"), fontweight="bold" if row["differ"] or watch else "normal")
    ax.stairs(cb["hist"], cb["edges"], fill=True, color=C_DATA, alpha=0.30, lw=0)
    ax.stairs(cb["hist"], cb["edges"], color=C_DATA, lw=0.5)
    _overlay(ax, cb, C_CB, lw=0.9)
    _overlay(ax, g2, C_G2, lw=0.9)
    t_cb, t_g2 = "CB " + _fmt(cb), "G2 " + _fmt(g2)
    if g2["status"] == "nonconv":
        t_g2 += f" nonconv({g2['iters']})"
    ax.text(0.97, 0.97, t_cb, transform=ax.transAxes, fontsize=4.6, va="top", ha="right", color=C_BAD if cb["status"] != "ok" else C_CB,
            bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.6))
    ax.text(0.97, 0.86, t_g2, transform=ax.transAxes, fontsize=4.6, va="top", ha="right", color=C_BAD if g2["status"] != "ok" else C_G2,
            bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.6))
    ax.set_xlim(cb["edges"][0], cb["edges"][-1])
    ax.set_ylim(0, max(float(cb["hist"].max()), 1.0) * 1.08)
    ax.set_xlabel("x = E - E'_M (MeV)", fontsize=5, labelpad=0.5)
    if row["differ"]:
        ms._frame(ax, C_FLAG, 2.0)
    elif row["g2_flag"] or row["cb_fail"]:
        ms._frame(ax, C_BAD, 1.4)
        for s in ax.spines.values():
            s.set_linestyle("--")


def module_pages(rows: list[dict], watch: set, title: str, pdf, start_page: int) -> int:
    per = ms.NCOL * ms.NROW
    n = math.ceil(len(rows) / per)
    for p in range(n):
        fig, axs = plt.subplots(ms.NROW, ms.NCOL, figsize=(8.27, 11.69))
        chunk = rows[p * per:(p + 1) * per]
        for ax, r in zip(axs.flat, chunk):
            draw_both(ax, r, r["module"] in watch)
        for ax in list(axs.flat)[len(chunk):]:
            ax.axis("off")
        fig.suptitle(f"{title}   ranks {p * per + 1}-{p * per + len(chunk)}   (page {start_page + p})", fontsize=8, y=0.995)
        fig.subplots_adjust(left=0.05, right=0.99, top=0.965, bottom=0.03, wspace=0.28, hspace=0.42)
        pdf.savefig(fig)
        plt.close(fig)
    return n


def stats(rows: list[dict], thr: float) -> dict:
    cb, g2 = np.array([r["cb"]["res"] for r in rows]), np.array([r["g2"]["res"] for r in rows])
    both = np.isfinite(cb) & np.isfinite(g2)
    z = np.array([r["z"] for r in rows])
    return dict(n=len(rows), n_cb=int(np.isfinite(cb).sum()), n_g2=int(np.isfinite(g2).sum()), n_both=int(both.sum()),
                med_cb=float(np.nanmedian(cb)) if np.isfinite(cb).any() else fc.NAN, med_g2=float(np.nanmedian(g2)) if np.isfinite(g2).any() else fc.NAN,
                med_cb_both=float(np.median(cb[both])) if both.any() else fc.NAN, med_g2_both=float(np.median(g2[both])) if both.any() else fc.NAN,
                up=sum(1 for r in rows if r["differ"] and r["d"] > 0), down=sum(1 for r in rows if r["differ"] and r["d"] < 0),
                undef=int((~np.isfinite(z)).sum()), nonconv=sum(1 for r in rows if r["g2_flag"] == "nonconv"), g2_fail=sum(1 for r in rows if r["g2_flag"] == "fail"),
                cb_fail=sum(1 for r in rows if r["cb_fail"]), thr=thr)


def cover(pdf, rt_name: str, meta: list[str], p: dict, t21: dict, st: dict, n_mod_pages: int, chk: tuple[int, int]):
    cb, g2 = p["cb"], p["g2"]
    lines = [
        f"Crystal Ball vs iterated Gaussian +-2 sigma, same out-of-sample energy spectra: {rt_name}", "", *meta, "",
        "Fit definitions (both on the OUT-OF-SAMPLE histogram of x = E - E'; res = 100 sigma / (E' + mu_x); errors from the unweighted curve_fit covariance scaled",
        "  by the residual variance, propagated to res; chi2/ndf = Pearson chi2, variance max(model, 1), in the fit's own window):",
        "  Crystal Ball (CB): energy_resolution_benchmark.cb_single, one Crystal Ball (alpha, n free) on [mu0 - win, mu0 + win/2], win = max(400 kS, 12 bins),"
        " mu0 = 0 per module"
        " (the module tables' definition) and the fixed-window Gaussian peak for the pool (as BM.fit_path); ndf = bins - 5.",
        "  Gaussian +-2 sigma (G2): fit_energy.gauss2s, iterated bin-integrated Gaussian on the bins within mu +- 2 sigma of the ELASTIC peak (seed: highest-x "
        "prominent local maximum of the 3-bin-smoothed histogram, sigma from its high-x half-maximum; the window never reaches below the valley to the Moller"
        " peak), re-windowed until |d mu| < 0.05 sigma and |d sigma| < 1 % or 10 iterations; ndf = bins - 3.  nonconv = not converged (values kept), few = < 50 counts or < 5 bins.",
        "  BM.gauss_2sigma (res_g2_oos of Table 21) is another iterated Gaussian +-2 sigma, seeded from the fixed-window Gaussian (as BM.fit_path), without the valley rule.", "",
        f"POOL (pages 2-4; run-summed, N = {p['N']}, E' = {p['eprime']:.1f} MeV):",
        f"  CB  sigma/mu = {_fmt(cb)}",
        f"  G2  sigma/mu = {_fmt(g2)}   ({g2['status']}, {g2['iters']} it)",
        f"  BM.gauss_2sigma seeded from the fixed-window Gaussian (as BM.fit_path), same histogram: {p['ref']:.3f} %",
        f"  Table 21 (mean +- SE over the splits): res_cb_oos {t21.get('cb', fc.NAN):.3f} +- {t21.get('cb_se', fc.NAN):.3f} %, res_g2_oos {t21.get('g2', fc.NAN):.3f} +- {t21.get('g2_se', fc.NAN):.3f} %", "",
        f"PER-MODULE (pages 5-{4 + n_mod_pages}; {st['n']} modules with e-p events): ORDER = |res_G2 - res_CB| / sigma_d descending (sigma_d = sqrt(err_CB^2 + err_G2^2), a "
        f"conservative marker because both fits use the same data), modules with an undefined difference last, ties by module number.",
        f"  moved UP by G2 (res_G2 > res_CB) by more than {st['thr']:g} sigma_d: {st['up']};  moved DOWN: {st['down']};  difference undefined (a fit failed / no errors): {st['undef']}",
        f"  CB failed {st['cb_fail']};  G2 not converged {st['nonconv']};  G2 failed (few / nofit) {st['g2_fail']}",
        f"  median res: CB {st['med_cb']:.3f} % (n = {st['n_cb']}), G2 {st['med_g2']:.3f} % (n = {st['n_g2']});  on the {st['n_both']} modules fitted by both: CB {st['med_cb_both']:.3f} %, G2 {st['med_g2_both']:.3f} %",
        f"  table check: {chk[0] - chk[1]} of {chk[0]} panel numbers (res_cb, res_g2, res_err_g2) equal the energy_module table columns", "",
        "Panel: blue = data; orange = CB curve and window (shaded); green = G2 curve and window (shaded); text: CB then G2 (sigma/mu +- err, chi2/ndf);",
        "  orange frame and bold orange title = |difference| > threshold; red dashed frame / red text = G2 nonconv or failed, or CB failed; purple title = watch-list module.",
    ]
    wrapped = []
    for ln in lines:
        wrapped += textwrap.wrap(ln, 120, subsequent_indent="    ", break_long_words=False) or [""]
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.05, 0.97, "\n".join(wrapped), va="top", ha="left", fontsize=6.4, family="monospace", linespacing=1.35)
    pdf.savefig(fig)
    plt.close(fig)


def build_pdf(out: Path, rt_name: str, emod: dict, idx, eprime: float, splits: list[dict], per_run: list[dict], t21: dict, meta: list[str],
              er: dict | None = None, thr: float = THR, watch=()) -> dict:
    """Write the comparison PDF; returns {pages, stats, pool}."""
    rows = [r for r in compare_modules(emod, idx, thr) if r["cb"]["status"] != "no_data"]
    p = pool_fits(emod["hist_pool_oos"], emod["edges_pool"], float(emod["kS"]), eprime)
    n_chk = n_bad = 0
    for r in rows:
        t = (er or {}).get(r["module"])
        if t is None:
            continue
        for fit, col in ((r["cb"], "res_pct_cb_oos"), (r["g2"], "res_pct_g2_oos"), (r["g2"], "res_err_g2_oos")):
            if col in t:
                key = "res_err" if col.startswith("res_err") else "res"
                a, b = fit[key], fc.fl(t[col])
                n_chk += 1
                n_bad += not ((math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12))
    st = stats(rows, thr)
    n_mod_pages = math.ceil(len(rows) / (ms.NCOL * ms.NROW))
    plt.rcParams["pdf.fonttype"] = 42
    out.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(out) as pdf:
        cover(pdf, rt_name, meta, p, t21, st, n_mod_pages, (n_chk, n_bad))
        pool_page(pdf, p, t21, rt_name, log=False)
        pool_page(pdf, p, t21, rt_name, log=True)
        split_page(pdf, splits, per_run, t21, rt_name)
        module_pages(rows, set(watch), f"{rt_name} CB (orange) vs Gaussian +-2s (green), by |diff|/sigma", pdf, 5)
    return dict(pages=4 + n_mod_pages, stats=st, pool=p, check=(n_chk, n_bad))


# ---------------------------------------------------------------------------------------------------------------- inputs
def table21_rt(in_dir: Path, rt: str) -> dict:
    hits = sorted(Path(in_dir).glob(fc.out_name(rt, "table21", "tsv", "[0-9]*")))   # not table21_stage2_<date>
    if not hits:
        return {}
    rows = fc.fs_io.read_tsv(hits[-1])[1]
    r = next((x for x in rows if x.get("kind") == "rt" and x.get("source") == "job"), None)
    return {} if r is None else dict(cb=fc.fl(r["res_cb_oos"]), cb_se=fc.fl(r["res_cb_oos_se"]), g2=fc.fl(r["res_g2_oos"]), g2_se=fc.fl(r["res_g2_oos_se"]),
                                     n_splits=r.get("n_splits"), file=hits[-1].name)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rt", required=True)
    ap.add_argument("--in-dir", type=Path, required=True)
    ap.add_argument("--tree", type=Path, default=fc.FS / "out" / "pass1_20261219")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--date", default=None)
    ap.add_argument("--thr", type=float, default=THR, help="difference marker threshold in sigma_d")
    ap.add_argument("--only", default=None, help="comma-separated modules (test / inspection)")
    ap.add_argument("--axis-majority", action="store_true")
    ap.add_argument("--allow-mixed-provenance", action="store_true")
    a = ap.parse_args(argv)
    fc.AXIS_MAJORITY, fc.ALLOW_MIXED = a.axis_majority, a.allow_mixed_provenance
    out = a.out or a.in_dir / f"fit_comparison_{a.rt}_{a.date or fc.today()}.pdf"
    rt, emod, _t, er, _tr, header = ms.load_inputs(a.rt, a.in_dir, a.tree, quiet=False)
    names = np.asarray(emod["modules"]).astype(str)
    idx = ms._order(names)
    if a.only:
        idx = [i for i in idx if names[i] in set(a.only.split(","))]
    keep = [r for r in rt.runs if not fc.calib_bad(fc.calib_text(rt.calib.get(r)))] or rt.runs
    keep = [r for r in keep if np.array_equal(rt.run_mod(r, "energy")["ep_mod"], emod["ep_mod"])]   # --axis-majority leaves out runs with another E' axis
    rows = rt.rows("energy_run")
    spl = [r for r in rows if r["kind"] == "split" and r.get("status", "ok") != "no_ep"]
    splits = [dict(run=int(r["run"]), res_cb_oos=fc.fl(r["res_cb_oos"]), res_g2_oos=fc.fl(r["res_g2_oos"]), eprime=fc.fl(r["eprime"])) for r in spl]
    eprime = float(np.nanmean([s["eprime"] for s in splits if s["run"] in keep]))
    per_run, first = [], {}
    for k, s in enumerate(splits):
        first.setdefault(s["run"], []).append(k)
    for r in keep:
        m = rt.run_mod(r, "energy")
        if m["edges_pool"].size < 2 or not np.sum(m["hist_pool_oos"]) or r not in first:
            continue
        pf = pool_fits(m["hist_pool_oos"], m["edges_pool"], float(m["kS"]), float(np.nanmean([splits[k]["eprime"] for k in first[r]])))
        per_run.append(dict(run=r, i=float(np.mean(first[r])), cb=pf["cb"], g2=pf["g2"]))
    t21 = table21_rt(a.in_dir, a.rt)
    meta = [f"Run set ({len(rt.runs)} runs): {rt.runs[0]} ... {rt.runs[-1]}; tables {t21.get('file', 'none')} (mean over {t21.get('n_splits', '?')} splits);"
            f" tree {a.tree}; runlist {header.get('runlist_name', '')}; PbWO4 modules only",
            f"Energy sum leaves out runs with poscorr skipped / gains unity / failed report: {[r for r in rt.runs if r not in keep] or 'none'} (also runs with another E' axis under --axis-majority)"]
    res = build_pdf(out, a.rt, emod, idx, eprime, splits, per_run, t21, meta, er, a.thr, fc.WATCH)
    p, st = res["pool"], res["stats"]
    print(f"{out}: {res['pages']} pages, {out.stat().st_size / 1e6:.2f} MB; pool CB {_fmt(p['cb'])}; G2 {_fmt(p['g2'])}; BM g2 (fixed-window seed) {p['ref']:.3f}; "
          f"Table 21 cb {t21.get('cb', fc.NAN):.3f} g2 {t21.get('g2', fc.NAN):.3f}; modules {st['n']}: up {st['up']} down {st['down']} undefined {st['undef']}; "
          f"median CB {st['med_cb']:.3f} G2 {st['med_g2']:.3f}; check {res['check'][0] - res['check'][1]}/{res['check'][0]}")
    return out


if __name__ == "__main__":
    main()
