#!/usr/bin/env python3
"""module_spectra.py -- per-module energy and e-p time spectra with their fits, one PDF per run type (package F5).

Inputs : --in-dir  the per-energy products directory (farm_scan_<rt>_{energy,time}_module_<date>.tsv, newest date; their header lists the run set),
         --tree    the fetched run tree <tree>/<rt>/run_<run>/{energy_mod,time_mod}.npz (default FS/out/pass1_20261219).
         The histograms are re-summed exactly as the tables were made (fit_energy.job_merged: runs whose calib flags say poscorr skipped /
         gains unity / failed report are left out of the energy sum; fit_time: all runs of the header's set), no other selection.
Fits   : the tables' own functions, not re-implemented.  Energy: the fit named in the energy_module table's `fit` column (fit_energy.py --module-fit;
         gauss2s from 2026-12-30, cb for older tables), on the OUT-OF-SAMPLE histogram hist_mod_oos, the one scan_summary.py reports as res_pct_oos.
         gauss2s = fit_energy.gauss2s (iterated Gaussian within mu +- 2 sigma of the elastic peak, seed rule in fit_energy.g2_seed; the +-2 sigma window
         is drawn); cb = energy_resolution_benchmark.cb_single (its fit_curve call is recorded to draw the curve and get the covariance).
         res = 100 sigma / (E'_M + mu_x).  Time: fit_time.core (ct_common.gauss_core on hist_ep), curve = the truncated
         normal of its core window mu +- nsig sigma.  Every mu, sigma, res and sigma_t in a panel is checked against the table row of the module
         (count on the cover page; --strict exits 1 on a difference).
Layout : A4 portrait, 4 x 6 panels per page ordered by module number (modules without events are not drawn, the cover counts them); energy pages first, then time pages.  Separate pages keep every panel the
         same size, with room for the numbers inside the panel; the module order is the same on both parts.
Output : --out (default <in-dir>/module_spectra_<rt>_<date>.pdf).
Usage  : module_spectra.py --rt 2p24GeV_H2 --in-dir out/local_pass1_20261219_2p24GeV_H2_56runs [--tree out/pass1_20261219] [--date 20261230]
         [--axis-majority] [--allow-mixed-provenance] [--only W1,W2] [--strict]
"""
from __future__ import annotations

import argparse
import contextlib
import inspect
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402
import fit_energy  # noqa: E402
import fit_time  # noqa: E402

fs_io = fc.fs_io
NCOL, NROW = 4, 6
C_DATA, C_FIT, C_BAD, C_NONE, C_WATCH = "#1f77b4", "#d62728", "#d62728", "#888888", "#7b2cbf"


# ---------------------------------------------------------------------------------------------------------------- fits
@contextlib.contextmanager
def _record_fit_curve(BM):
    """Record (x, y, (p, cov)) of every BM.fit_curve call inside the block (the fit itself is unchanged)."""
    orig, calls = BM.fit_curve, []

    def wrapped(f, x, y, *a, **k):
        r = orig(f, x, y, *a, **k)
        calls.append((np.asarray(x, float), np.asarray(y, float), r))
        return r

    BM.fit_curve = wrapped
    try:
        yield calls
    finally:
        BM.fit_curve = orig


def energy_fit(mod: dict, j: int, key: str = "hist_mod_oos", method: str = "gauss2s", mu0: float = 0.0) -> dict:
    """The table's fit of module j (fit_energy.fit_hists, `method` gauss2s | cb) with curve, errors, chi2/ndf and status (ok | nonconv | fail | no_data).
    mu0: Crystal Ball seed (the tables use 0; fit_comparison.py seeds the pool fit with the fixed-window Gaussian peak as BM.fit_path does)."""
    BM = fc.analysis()[2]
    edges = np.asarray(mod["edges_mod"], float)
    ep, N = float(mod["ep_mod"][j]), int(mod["n_pool_mod"][j])
    r = dict(module=str(mod["modules"][j]), ep=ep, N=N, mu=fc.NAN, sigma=fc.NAN, res=fc.NAN, res_err=fc.NAN, chi2=fc.NAN, ndf=0, hist=None,
             edges=edges, curve=None, window=None, status="no_data" if N == 0 or edges.size < 2 else "fail", method=method, iters=0)
    if edges.size < 2:
        return r
    c, bw, kS = 0.5 * (edges[:-1] + edges[1:]), float(edges[1] - edges[0]), float(mod["kS"])
    y = np.asarray(mod[key][j], float)
    r["hist"] = y
    if method == "gauss2s":
        g = fit_energy.gauss2s(c, y, bw, ep)
        r.update({k: g[k] for k in ("mu", "sigma", "res", "res_err", "chi2", "ndf", "window", "curve", "iters")})
        if g["status"] in ("ok", "nonconv") and N > 0:
            r["status"] = g["status"]
        return r
    with _record_fit_curve(BM) as calls:
        mu, sg = BM.cb_single(c, y, edges[0], edges[-1], bw, kS, mu0)
    r["mu"], r["sigma"] = mu, sg
    if calls:
        x, yy, (p, cov) = calls[-1]
        r["window"] = (float(x.min() - 0.5 * bw), float(x.max() + 0.5 * bw))
        if p is not None and np.isfinite(sg):
            xs = np.linspace(*r["window"], 200)
            r["curve"] = (xs, BM.crystal_ball(xs, *p))
            f = BM.crystal_ball(x, *p)
            r["chi2"], r["ndf"] = float(np.sum((yy - f) ** 2 / np.maximum(f, 1.0))), max(len(x) - len(p), 1)
            d = ep + mu
            r["res"] = 100.0 * sg / d
            if cov is not None and np.ndim(cov) == 2 and np.all(np.isfinite(cov[1:3, 1:3])):
                g = np.array([-sg / d ** 2, 1.0 / d])        # d res / d (mu, sigma)
                v = float(g @ cov[1:3, 1:3] @ g)
                r["res_err"] = 100.0 * math.sqrt(v) if v >= 0 else fc.NAN
    if np.isfinite(sg) and N > 0:
        r["status"] = "ok"
    return r


def time_fit(mod: dict, j: int, sample: str = "ep") -> dict:
    """The table's fit of module j (fit_time.core) with the core-window curve and chi2/ndf (ps units)."""
    edges = np.asarray(mod["edges"], float)
    h = np.asarray(mod[f"hist_{sample}"][j], np.int64)
    r = fit_time.core(h, edges)
    r.update(module=str(mod["modules"][j]), hist=h, edges=1e3 * edges, curve=None, window=None, chi2=fc.NAN, ndf=0)
    if r["status"] == "no_ep" and r["n"] == 0:
        r["status"] = "no_data"
    mu, s, nc = r["mu_ps"], r["sig_core_ps"], r["n_core"]
    if np.isfinite(s) and s > 0 and nc > 0:
        nsig = inspect.signature(fc.analysis()[3].gauss_core).parameters["nsig"].default
        a, b = mu - nsig * s, mu + nsig * s
        z = math.erf(nsig / math.sqrt(2.0))
        pdf = lambda x: nc / z * np.exp(-0.5 * ((x - mu) / s) ** 2) / (s * math.sqrt(2 * math.pi))   # noqa: E731
        xs = np.linspace(a, b, 120)
        r["curve"], r["window"] = (xs, pdf(xs) * (edges[1] - edges[0]) * 1e3), (a, b)
        c = 0.5 * (r["edges"][:-1] + r["edges"][1:])
        m = (c >= a) & (c <= b)
        f = pdf(c[m]) * (r["edges"][1] - r["edges"][0])
        r["chi2"], r["ndf"] = float(np.sum((h[m] - f) ** 2 / np.maximum(f, 1.0))), max(int(m.sum()) - 2, 1)
    return r


# ---------------------------------------------------------------------------------------------------------------- panels
def _order(names) -> list[int]:
    return sorted(range(len(names)), key=lambda i: int(str(names[i])[1:]))


def _frame(ax, colour, lw=1.6):
    for s in ax.spines.values():
        s.set_edgecolor(colour)
        s.set_linewidth(lw)


def draw_energy(ax, r: dict, watch: bool):
    ax.tick_params(labelsize=5, length=2, pad=1)
    ax.set_title(f"{r['module']}  E'={r['ep']:.0f}  N={r['N']}" if r["N"] else r["module"], fontsize=6.5, pad=2, color=C_WATCH if watch else "k",
                 fontweight="bold" if watch else "normal")
    if r["hist"] is None or r["N"] == 0:
        ax.text(0.5, 0.5, "no e-p events", ha="center", va="center", transform=ax.transAxes, fontsize=6, color=C_NONE)
        _frame(ax, C_NONE)
        return
    ax.stairs(r["hist"], r["edges"], fill=True, color=C_DATA, alpha=0.35, lw=0)
    ax.stairs(r["hist"], r["edges"], color=C_DATA, lw=0.6)
    if r["curve"] is not None:
        ax.plot(*r["curve"], color=C_FIT, lw=0.9)
    if r.get("method") == "gauss2s" and r["window"] is not None:
        ax.axvspan(*r["window"], color=C_FIT, alpha=0.08, lw=0)
    ok = r["status"] == "ok"
    txt = (f"mu_x={r['mu']:.1f} MeV\nsig/mu={r['res']:.2f}+-{r['res_err']:.2f} %\nchi2/ndf={r['chi2']:.1f}/{r['ndf']}" if r["status"] in ("ok", "nonconv")
           else "fit failed")
    if r["status"] == "nonconv":
        txt += f"\nnot converged ({r['iters']} it)"
    ax.text(0.97, 0.97, txt, transform=ax.transAxes, fontsize=5, va="top", ha="right", color="k" if ok else C_BAD,   # right: the Moller peak is at low x
            bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.8))
    ax.set_xlim(r["edges"][0], r["edges"][-1])
    ax.set_ylim(0, max(float(r["hist"].max()), 1.0) * 1.08)
    ax.set_xlabel("x = E - E'_M (MeV)", fontsize=5, labelpad=0.5)
    if not ok:
        _frame(ax, C_BAD)


def draw_time(ax, r: dict, watch: bool):
    ax.tick_params(labelsize=5, length=2, pad=1)
    ax.set_title(f"{r['module']}  n={r['n']}" if r["n"] else r["module"], fontsize=6.5, pad=2, color=C_WATCH if watch else "k",
                 fontweight="bold" if watch else "normal")
    if r["n"] == 0:
        ax.text(0.5, 0.5, "no e-p time sample", ha="center", va="center", transform=ax.transAxes, fontsize=6, color=C_NONE)
        _frame(ax, C_NONE)
        return
    ax.stairs(r["hist"], r["edges"], fill=True, color=C_DATA, alpha=0.35, lw=0)
    ax.stairs(r["hist"], r["edges"], color=C_DATA, lw=0.6)
    if r["curve"] is not None:
        ax.plot(*r["curve"], color=C_FIT, lw=0.9)
    ok = r["status"] == "ok"
    txt = (f"sig_t={r['sig_core_ps']:.1f}+-{r['err_core_ps']:.1f} ps\nmu={r['mu_ps']:.1f} ps\nchi2/ndf={r['chi2']:.1f}/{r['ndf']}"
           if np.isfinite(r["sig_core_ps"]) else "fit failed")
    if not ok:
        txt += "\n(excluded: n < floor)" if r["status"] == "sparse" else ""
    ax.text(0.03, 0.97, txt, transform=ax.transAxes, fontsize=5, va="top", ha="left", color="k" if ok else C_BAD,
            bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.8))
    mu, s = r["mu_ps"], r["sig_core_ps"]
    lim = (mu - 6 * s, mu + 6 * s) if np.isfinite(mu) and np.isfinite(s) and s > 0 else (r["edges"][0], r["edges"][-1])
    ax.set_xlim(max(lim[0], r["edges"][0]), min(lim[1], r["edges"][-1]))
    sel = (0.5 * (r["edges"][:-1] + r["edges"][1:]) >= ax.get_xlim()[0]) & (0.5 * (r["edges"][:-1] + r["edges"][1:]) <= ax.get_xlim()[1])
    ax.set_ylim(0, max(float(r["hist"][sel].max()) if sel.any() else 1.0, 1.0) * 1.08)
    ax.set_xlabel("RF residual (ps)", fontsize=5, labelpad=0.5)
    if not ok:
        _frame(ax, C_BAD)


def pages(fits: list[dict], draw, watch: set, title: str, pdf, start_page: int):
    """4 x 6 panels per page, in the order of `fits`."""
    per = NCOL * NROW
    n_pages = math.ceil(len(fits) / per)
    for p in range(n_pages):
        fig, axs = plt.subplots(NROW, NCOL, figsize=(8.27, 11.69))
        chunk = fits[p * per:(p + 1) * per]
        for ax, r in zip(axs.flat, chunk):
            draw(ax, r, r["module"] in watch)
        for ax in list(axs.flat)[len(chunk):]:
            ax.axis("off")
        fig.suptitle(f"{title}   {chunk[0]['module']} - {chunk[-1]['module']}   (page {start_page + p})", fontsize=8, y=0.995)
        fig.subplots_adjust(left=0.05, right=0.99, top=0.965, bottom=0.03, wspace=0.28, hspace=0.42)
        pdf.savefig(fig)
        plt.close(fig)
    return n_pages


# ---------------------------------------------------------------------------------------------------------------- inputs
def newest(in_dir: Path, rt: str, kind: str) -> Path:
    hits = sorted(Path(in_dir).glob(fc.out_name(rt, kind, "tsv", "*")))
    if not hits:
        raise FileNotFoundError(f"{in_dir}: no farm_scan_{rt}_{kind}_<date>.tsv (run fit_energy.py / fit_time.py first)")
    return hits[-1]


def load_inputs(rt_name: str, in_dir: Path, tree: Path, quiet: bool = True):
    """(rt, energy_mod, time_mod, energy table rows (job), time table rows (ep), header) re-summed as the tables were made."""
    eh, erows = fs_io.read_tsv(newest(in_dir, rt_name, "energy_module"))
    th, trows = fs_io.read_tsv(newest(in_dir, rt_name, "time_module"))
    rt = fc.RT(tree, rt_name, quiet=quiet)
    want = [int(x) for x in eh["runs"]]
    if [int(x) for x in th["runs"]] != want:
        raise fc.ProvenanceError("energy and time tables list different runs")
    miss = sorted(set(want) - set(rt.runs))
    if miss:
        raise fc.ProvenanceError(f"{tree}: runs of the table header missing or incomplete: {miss}")
    rt.runs = want                                  # the run set of the tables (e.g. without the GEM-only runs)
    emod, tmod = fit_energy.job_merged(rt), rt.merged("time")
    er = {r["module"]: r for r in erows if r.get("source") == "job"}
    tr = {r["module"]: r for r in trows if r.get("sample") == "ep"}
    return rt, emod, tmod, er, tr, eh


def check_tables(efits, tfits, er, tr, rtol=1e-9) -> tuple[int, int, list[str]]:
    """Compare every panel number with the table row; (n compared, n different, messages)."""
    n, bad, msg = 0, 0, []

    def same(a, b):
        return (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=rtol, abs_tol=1e-12)

    for r in efits:
        t = er.get(r["module"])
        for pk, tk in (("mu", "mu_x_oos"), ("sigma", "sigma_oos"), ("res", "res_pct_oos")) + ((("res_err", "res_err_g2_oos"),) if t and "res_err_g2_oos" in t and r.get("method") == "gauss2s" else ()):
            n += 1
            if t is None or not same(r[pk], fc.fl(t[tk])):
                bad += 1
                msg.append(f"energy {r['module']} {pk}: panel {r[pk]!r} table {t and t[tk]}")
    for r in tfits:
        t = tr.get(r["module"])
        for pk, tk in (("mu_ps", "mu_ps"), ("sig_core_ps", "sig_core_ps"), ("err_core_ps", "err_core_ps")):
            n += 1
            if t is None or not same(r[pk], fc.fl(t[tk])):
                bad += 1
                msg.append(f"time {r['module']} {pk}: panel {r[pk]!r} table {t and t[tk]}")
    return n, bad, msg


def cover(pdf, rt, in_dir, header, efits, tfits, n_e_pages, n_t_pages, chk, tree):
    fig = plt.figure(figsize=(8.27, 11.69))
    runs = rt.runs
    calib_out = [r for r in runs if fc.calib_bad(fc.calib_text(rt.calib.get(r)))]
    if len(calib_out) == len(runs):        # fit_energy.job_merged sums all runs when every run is flagged
        calib_out = []
    e_fail = [r["module"] for r in efits if r["status"] == "fail"]
    e_nc = [r["module"] for r in efits if r["status"] == "nonconv"]
    meth = efits[0]["method"] if efits else "cb"
    e_none = [r["module"] for r in efits if r["status"] == "no_data"]
    t_sparse = [r["module"] for r in tfits if r["status"] == "sparse"]
    t_none = [r["module"] for r in tfits if r["status"] == "no_data"]
    t_nofit = [r["module"] for r in tfits if r["status"] == "sparse" and not np.isfinite(r["sig_core_ps"])]
    lines = [
        f"Per-module energy and e-p time spectra with fits: {rt.rt}",
        "",
        f"Run set ({len(runs)} runs): {runs[0]} ... {runs[-1]}   tables: {Path(newest(in_dir, rt.rt, 'energy_module')).name}",
        f"  runs: {' '.join(map(str, runs))}",
        f"  left out of the energy sum (calib flags: poscorr skipped / gains unity / failed report): {' '.join(map(str, calib_out)) or 'none'}",
        f"  tree {tree}; runlist {header.get('runlist_name', '')}; job git {str(header.get('job_git_hash', ''))[:9]}; PbWO4 modules only",
        "",
        "Energy panel (%s): run-summed OUT-OF-SAMPLE histogram of x = E - E'_M (MeV) of the e-p pool clusters of the seed module, the" % (f"pages 2-{1 + n_e_pages}" if n_e_pages else "none drawn"),
        "  histogram the per-module resolution fit uses and scan_summary reports (res_pct_oos).  " + (
            "Fit (user decision 2026-12-30): iterated Gaussian within mu +- 2 sigma of the ELASTIC e-p peak (fit_energy.gauss2s).  Seed: the highest-x"
            " local maximum of the 3-bin-smoothed histogram with height >= 20 % of the maximum (the Moller e-e peak lies below it), sigma from the half-maximum"
            " crossing on its high-x side; each fit (bin-integrated Gaussian, unweighted least squares on the bins whose centres lie in the previous mu +- 2 sigma)"
            " re-windows the next one until |d mu| < 0.05 sigma and |d sigma| < 1 % sigma or 10 iterations; the final window is shaded and the curve drawn over it."
            if meth == "gauss2s" else
            "Fit: energy_resolution_benchmark.cb_single, Crystal Ball on [-win, +win/2], win = max(400 kS, 12 bins); curve drawn over the fit window."),
        "  mu_x = fitted peak position, sig/mu = 100 sigma / (E'_M + mu_x) in %",
        "  with the error propagated from the covariance of the unweighted curve_fit (scaled by its residual variance), chi2/ndf = Pearson chi2 in the fit window (variance max(model, 1)), ndf = bins - %d." % (3 if meth == "gauss2s" else 5),
        "",
        "Time panel (%s): run-summed e-p RF residual (ps, 10 ps bins).  Fit: fit_time.core = ct_common.gauss_core (unbinned truncated normal," % (f"pages {2 + n_e_pages}-{1 + n_e_pages + n_t_pages}" if n_t_pages else "none drawn"),
        "  core window mu +- 2 sigma_t, drawn); sig_t = sigma_core with the table error sigma/sqrt(2 n_core); chi2/ndf in the core window (Pearson, ndf = bins - 2).",
        "",
        "Colour code: blue = data; red curve = fit; red frame and red text = fit failed or excluded from the tables' summaries (energy: N > 0 but no fit, or the Gaussian iteration not converged, which the summaries keep;",
        "  time: status sparse, n < %d clusters or no finite sigma); grey frame = no events (no e-p energy pool / no e-p time sample); purple bold title =" % fc.analysis()[3].SIG_FLOOR_N,
        "  watch-list module (%s)." % " ".join(fc.WATCH),
        "",
        f"Energy modules: {len(efits)} on the axis, {len(efits) - len(e_none) - len(e_fail) - len(e_nc)} fitted, {len(e_nc)} not converged ({' '.join(e_nc) or 'none'}), {len(e_fail)} fit failed, {len(e_none)} without e-p events (not drawn).",
        f"Time modules: {len(tfits)} on the axis, {len(tfits) - len(t_sparse) - len(t_none)} fitted (status ok), {len(t_sparse)} sparse/excluded "
        f"({len(t_nofit)} without a finite sigma), {len(t_none)} without a time sample (not drawn).",
        f"Table check: {chk[0] - chk[1]} of {chk[0]} panel numbers (mu_x, sigma, res of the energy fit; mu, sigma_t, error of the time fit) equal the table entries.",
        f"Energy fit failed: {' '.join(e_fail) or 'none'}",
    ]
    import textwrap
    wrapped = []
    for ln in lines:
        wrapped += textwrap.wrap(ln, 118, subsequent_indent="    ", break_long_words=False) or [""]
    fig.text(0.05, 0.97, "\n".join(wrapped), va="top", ha="left", fontsize=6.6, family="monospace", linespacing=1.35)
    pdf.savefig(fig)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rt", required=True)
    ap.add_argument("--in-dir", type=Path, required=True, help="per-energy products directory (tables with the run set in the header)")
    ap.add_argument("--tree", type=Path, default=fc.FS / "out" / "pass1_20261219", help="fetched run tree <tree>/<rt>/run_<run>/")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--date", default=None, help="YYYYMMDD in the default output name (default today)")
    ap.add_argument("--axis-majority", action="store_true")
    ap.add_argument("--allow-mixed-provenance", action="store_true")
    ap.add_argument("--only", default=None, help="comma-separated modules to draw (test / inspection); the cover then counts only these")
    ap.add_argument("--strict", action="store_true", help="exit 1 when a panel number differs from the table")
    a = ap.parse_args(argv)
    fc.AXIS_MAJORITY, fc.ALLOW_MIXED = a.axis_majority, a.allow_mixed_provenance
    date = a.date or fc.today()
    out = a.out or a.in_dir / f"module_spectra_{a.rt}_{date}.pdf"
    rt, emod, tmod, er, tr, header = load_inputs(a.rt, a.in_dir, a.tree, quiet=False)
    names = np.asarray(emod["modules"]).astype(str)
    idx = _order(names)
    if a.only:
        keep = set(a.only.split(","))
        idx = [i for i in idx if names[i] in keep]
    erows = list(er.values())
    method = erows[0].get("fit", "cb") if erows else "cb"        # the fit of the table (tables before 20261230 have no `fit` column: Crystal Ball)
    efits = [energy_fit(emod, j, method=method) for j in idx]
    tfits = [time_fit(tmod, j) for j in idx]
    chk = check_tables(efits, tfits, er, tr)
    for m in chk[2][:10]:
        print("TABLE MISMATCH", m, file=sys.stderr)
    plt.rcParams["pdf.fonttype"] = 42
    watch = set(fc.WATCH)
    per = NCOL * NROW
    edraw = [r for r in efits if r["status"] != "no_data"]      # modules without events have nothing to draw: counted on the cover
    tdraw = [r for r in tfits if r["status"] != "no_data"]
    n_e, n_t = math.ceil(len(edraw) / per), math.ceil(len(tdraw) / per)
    out.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(out) as pdf:
        cover(pdf, rt, a.in_dir, header, efits, tfits, n_e, n_t, chk, a.tree)
        pages(edraw, draw_energy, watch, f"{a.rt} energy x = E - E'_M, out-of-sample, " + ("Gaussian +-2 sigma (iterated)" if method == "gauss2s" else "Crystal Ball"), pdf, 2)
        pages(tdraw, draw_time, watch, f"{a.rt} e-p RF time residual, core Gaussian", pdf, 2 + n_e)
    print(f"{out}: {1 + n_e + n_t} pages, {chk[0] - chk[1]}/{chk[0]} numbers equal the tables; energy fit failed "
          f"{sum(r['status'] == 'fail' for r in efits)}, not converged {sum(r['status'] == 'nonconv' for r in efits)}, no e-p {sum(r['status'] == 'no_data' for r in efits)}; time sparse "
          f"{sum(r['status'] == 'sparse' for r in tfits)}, no sample {sum(r['status'] == 'no_data' for r in tfits)}")
    if a.strict and chk[1]:
        sys.exit(1)
    return out


if __name__ == "__main__":
    main()
