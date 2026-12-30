#!/usr/bin/env python3
"""fit_energy.py -- per-module energy fits (iterated Gaussian +-2 sigma by default, Crystal Ball optional) and the Table 21 rows (package F3, D6, D13).

Inputs : the out tree through fs_common (energy_mod.npz summed over the runs of each rt, energy_run.tsv rows, stage 2 when present).
Method : per PbWO4 module, on the merged histogram of x = E - E'_M (bin and axis from the file), in sample and out of sample; res_pct = 100 sigma / (E'_M + mu).
         --module-fit gauss2s (default, user decision 2026-12-30: the Moller e-e peak below the elastic e-p peak biases a single Crystal Ball):
         `gauss2s` below, an iterated Gaussian on mu +- 2 sigma.  --module-fit cb: BM.cb_single (energy_resolution_benchmark, not re-implemented), the
         earlier definition, on [-win, +win/2] around the seed x = 0.  The table always carries both (main columns = the chosen fit, `*_cb` / `*_g2`
         side by side, g2 diagnostics res_err / chi2 / ndf / n_win / iter / conv / status).  Modules with too few counts give NaN rows (kept, never
         masked); the watch-list rows carry watch = 1.
Outputs (<out-dir>/farm_scan_<rt>_<kind>_<date>.tsv, fs_io header):
  (job energy_module sums leave out runs whose manifest calib flags say poscorr skipped / gains unity / failed report; the table21 rt row does not)
  energy_module  one row per module (and per source job | stage2): N, mu_x, sigma, res_pct and the *_oos fits (chosen fit in `fit`), the cb / g2 columns of both fits
  table21        Table 21 style rows: kind run (one per run and source: res_cb_oos +- SE, res_cb +- SE, res_g2_oos, sep_pi, tails, eff, leak,
                 yield_pct, n_splits, status) and kind rt (mean +- SE over all split rows of the rt, BM.mean_se as BM summary.tsv, n_runs).
                 Rows with status no_ep / sparse (empty-target rt, too few events) are carried with their label.
--chain v3|v4 (default v3): v4 takes the stage-2 chunks report_<K>_v4 (stage2_report.py --chain v4), tags the products _v4 (file kind
  <kind>_v4, tag T_v4) and adds a chain column; v3 and v4 rows coexist.  Ta run types always use the v3 chunks (user decision), labelled
  chain = v3 (Ta).  The job (stage-1) rows are v3 in both; only the stage-2 rows change.
--stage2-table: only the stage-2 Table 21 (kind table21_stage2: the stage-2 run and rt rows, mean +- SE over all split rows of the chunks); no module fits.
  The chunk rows come from one BM.report per chunk of runs (ring calibration over the chunk's runs), so the rt row is the mean of per-chunk calibrations.
Usage: fit_energy.py <out tree> [--tag T] [--out-dir D] [--chain v3|v4] [--module-fit cb|gauss2s] [--stage2-table] [--allow-mixed-provenance]
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks
from scipy.special import erf

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402


RUN_COLS = ("res_cb_oos", "res_cb_oos_se", "res_cb", "res_cb_se", "res_g2_oos", "res_g2_oos_se", "res_g2", "res_g2_se", "mu_ep_oos",
            "mu_ep", "sep_pi_oos", "sep_pi_oos_se", "sep_pi", "sep_pi_se", "tail_lo3_oos", "tail_hi3_oos", "tail_lo_f_oos", "tail_hi_f_oos",
            "tail_lo3", "tail_hi3", "tail_lo_f", "tail_hi_f", "eff_cut_oos", "eff_cut", "leak_cut_oos", "leak_cut", "yield_pct", "n_pool",
            "n_used", "n_range", "n_splits", "eprime")


G2_NSIGMA, G2_MAX_ITER, G2_TOL_MU, G2_TOL_SIG = 2.0, 10, 0.05, 0.01   # window half width (sigma), iteration cap, |d mu| < 0.05 sigma, |d sigma| < 1 % sigma
G2_MIN_COUNTS, G2_MIN_BINS = 50, 5                  # counts and bins in the fit window below which the fit is failed (counts: BM.cb_single's minimum)
G2_PEAK_FRAC = 0.2                                  # a local maximum is "prominent" when its 3-bin-smoothed height is >= 20 % of the histogram maximum


def g2_seed(c: np.ndarray, y: np.ndarray, bw: float) -> tuple[float, float, float]:
    """Seed (mu0, sigma0, x_valley) of the elastic e-p peak.  The histogram is smoothed with a 3-bin running mean; the elastic peak is the HIGHEST-x
    local maximum (scipy find_peaks, interior bins) whose smoothed height is >= G2_PEAK_FRAC of the largest bin; the Moller e-e peak lies below it (lower
    x), so a larger Moller peak does not capture the seed.  With no such interior maximum the argmax is used.  mu0 = centre of that bin; sigma0 =
    (x of the half-maximum crossing on the HIGH-x side of the peak - mu0) / 1.1774, because the low-x side carries the Moller / tail; when the
    high side never falls to half maximum the low-side crossing is used, then 3 bins.  sigma0 >= 1.25 bins, so the first window holds >= 5 bins.
    x_valley = x of the minimum of the smoothed histogram between the elastic peak and the next prominent peak below it (the Moller peak), -inf when
    there is none: the fit window never extends below it (a Moller peak 2-3 sigma below the elastic one would otherwise pull the window onto itself)."""
    ys = np.convolve(y.astype(float), np.ones(3) / 3.0, mode="same")
    if ys.max() <= 0:
        return float(c[0]), 3.0 * bw, -math.inf
    pk, _ = find_peaks(ys, height=G2_PEAK_FRAC * ys.max())
    i = int(pk[-1]) if pk.size else int(np.argmax(ys))
    valley = -math.inf
    if pk.size > 1:
        j0 = int(pk[-2])
        valley = float(c[j0 + int(np.argmin(ys[j0:i + 1]))])
    half = 0.5 * ys[i]
    sig = None
    for step in (1, -1):
        j = i
        while 0 <= j + step < len(ys) and ys[j + step] > half:
            j += step
        k = j + step
        if 0 <= k < len(ys):                         # linear interpolation of the half-maximum crossing between j and k
            xh = c[j] + (half - ys[j]) / (ys[k] - ys[j]) * (c[k] - c[j])
            sig = abs(xh - c[i]) / 1.1774
            break
    sig = 3.0 * bw if sig is None else sig
    return float(c[i]), max(sig, 1.25 * bw), valley


def _gauss_bins(edges, N, mu, sg):
    """Counts per bin of a Gaussian of total N (bin-integrated, not the density at the bin centre)."""
    z = (np.asarray(edges, float) - mu) / (sg * math.sqrt(2.0))
    return 0.5 * N * np.diff(erf(z))


def gauss2s(c: np.ndarray, y: np.ndarray, bw: float, ep: float = float("nan")) -> dict:
    """Iterated Gaussian within +-2 sigma of the elastic e-p peak of histogram (centres c, counts y, bin width bw).
    Start (mu0, sigma0) = g2_seed; the window never extends below the valley to the Moller peak (g2_seed).  Each iteration fits a bin-integrated Gaussian (parameters N, mu, sigma; unweighted curve_fit, the same
    least-squares as BM.fit_curve) to the bins whose centres lie in [mu - 2 sigma, mu + 2 sigma] of the previous fit, then re-windows on the new
    mu +- 2 sigma.  Converged when |d mu| < 0.05 sigma and |d sigma| < 1 % sigma (or the window holds the same bins as the previous iteration, a
    fixed point), at most 10 iterations.  Result: mu, sigma, res = 100 sigma / (ep + mu) (needs ep), res_err (curve_fit covariance scaled by the
    residual variance, propagated), chi2 / ndf (Pearson, variance max(model, 1), ndf = bins - 3) and n_win (counts) in the final window, iters, conv,
    window (lo, hi), curve (x, density), status: ok | nonconv (values of the last fit kept) | few (n_win < 50 or < 5 bins: values NaN) | nofit | empty."""
    from scipy.optimize import curve_fit
    nan = float("nan")
    out = dict(mu=nan, sigma=nan, res=nan, res_err=nan, chi2=nan, ndf=0, n_win=0, iters=0, conv=False, window=None, curve=None, status="empty")
    y = np.asarray(y, float)
    if y.sum() <= 0:
        return out
    mu, sg, valley = g2_seed(c, y, bw)
    prev_sel, fit = None, None
    for it in range(1, G2_MAX_ITER + 1):
        lo, hi = mu - G2_NSIGMA * sg, mu + G2_NSIGMA * sg
        sel = (c >= max(lo, valley)) & (c <= hi)
        n_win = float(y[sel].sum())
        if sel.sum() < G2_MIN_BINS or n_win < G2_MIN_COUNTS:
            if fit is None:
                out.update(n_win=int(n_win), iters=it, status="few")
                return out
            break                                    # keep the last fit's n_win / iters (they describe the reported window)
        e = np.append(c[sel] - 0.5 * bw, c[sel][-1] + 0.5 * bw)      # bin edges of the window (bins are contiguous)
        try:
            p, cov = curve_fit(lambda _x, N, m, s: _gauss_bins(e, N, m, s), c[sel], y[sel], p0=[n_win, mu, sg],
                               bounds=([0, c[sel][0] - bw, 0.1 * bw], [np.inf, c[sel][-1] + bw, 4.0 * (hi - lo)]), maxfev=5000)
        except Exception:
            out.update(iters=it, status="nofit" if fit is None else "nonconv")
            if fit is None:
                return out
            break
        dmu, dsg = abs(p[1] - mu), abs(abs(p[2]) - sg)
        fit = (p, cov, sel, e)
        out.update(iters=it, n_win=int(n_win))
        same = prev_sel is not None and np.array_equal(sel, prev_sel)
        mu_new, sg_new = float(p[1]), abs(float(p[2]))
        conv = (dmu < G2_TOL_MU * sg and dsg < G2_TOL_SIG * sg) or same
        mu, sg, prev_sel = mu_new, sg_new, sel
        if conv:
            out["conv"] = True
            break
    p, cov, sel, e = fit
    f = _gauss_bins(e, *p)
    out.update(mu=float(p[1]), sigma=abs(float(p[2])), status="ok" if out["conv"] else "nonconv", window=(float(e[0]), float(e[-1])),
               chi2=float(np.sum((y[sel] - f) ** 2 / np.maximum(f, 1.0))), ndf=max(int(sel.sum()) - 3, 1))
    xs = np.linspace(e[0], e[-1], 200)
    out["curve"] = (xs, p[0] * np.exp(-0.5 * ((xs - p[1]) / p[2]) ** 2) / (abs(p[2]) * math.sqrt(2 * math.pi)) * bw)
    if math.isfinite(ep):
        d = ep + out["mu"]
        out["res"] = 100.0 * out["sigma"] / d
        if np.ndim(cov) == 2 and np.all(np.isfinite(cov[1:3, 1:3])):
            g = np.array([-out["sigma"] / d ** 2, 1.0 / d])
            v = float(g @ cov[1:3, 1:3] @ g)
            out["res_err"] = 100.0 * math.sqrt(v) if v >= 0 else nan
    return out


def fit_hists(mod: dict, method: str = "gauss2s") -> dict:
    """Per-module fits of an energy_mod dict -> {mu_x, sigma, mu_x_oos, sigma_oos} (arrays [n_mod], NaN when not fitted) by `method` (gauss2s | cb),
    plus, for gauss2s, the diagnostics g2[<sample>] = list of gauss2s result dicts per module (sample "" | "_oos")."""
    BM = fc.analysis()[2]
    n = len(mod["modules"])
    out = {k: np.full(n, fc.NAN) for k in ("mu_x", "sigma", "mu_x_oos", "sigma_oos")}
    out["g2"] = {"": [None] * n, "_oos": [None] * n}
    edges = np.asarray(mod["edges_mod"], float)
    if edges.size < 2:
        return out
    c, bw, kS = 0.5 * (edges[:-1] + edges[1:]), float(edges[1] - edges[0]), float(mod["kS"])
    for suf, key in (("", "hist_mod"), ("_oos", "hist_mod_oos")):
        for j in range(n):
            y = np.asarray(mod[key][j], float)
            if method == "cb":
                out["mu_x" + suf][j], out["sigma" + suf][j] = BM.cb_single(c, y, edges[0], edges[-1], bw, kS, 0.0)   # NaN below BM's own minimum count
            else:
                r = out["g2"][suf][j] = gauss2s(c, y, bw, float(mod["ep_mod"][j]))
                out["mu_x" + suf][j], out["sigma" + suf][j] = r["mu"], r["sigma"]
    return out


def fit_hists_both(mod: dict, method: str = "gauss2s") -> dict:
    """fit_hists by `method` (main arrays) plus both fits for the side-by-side columns: {mu_x, sigma, ..., cb: fit_hists cb, g2: fit_hists gauss2s}."""
    cb, g2 = fit_hists(mod, "cb"), fit_hists(mod, "gauss2s")
    main = dict(cb if method == "cb" else g2)
    return dict(main, cb=cb, g2=g2)


def chain_label(rt: fc.RT, source: str) -> str:
    """chain column: job rows are v3; stage-2 rows are the rt's effective chain, Ta labelled as the forced v3."""
    if source == "job":
        return "v3"
    return "v3 (Ta)" if fc.fs_io.is_ta(rt.rt) else rt.chain


def job_merged(rt: fc.RT) -> dict:
    """Sum of the job energy_mod over the runs, without the runs whose manifest calib flags say poscorr skipped / gains unity / failed report
    (their pooled events are not from the full calibration); all runs when every run is flagged."""
    keep = [r for r in rt.runs if not fc.calib_bad(fc.calib_text(rt.calib.get(r)))]
    return fc.sum_mods([rt.run_mod(r, "energy") for r in keep or rt.runs], f"{rt.rt} energy")


def _g2cols(fit: dict, suf: str, n: int) -> dict:
    """gauss2s side columns of one sample (suf "" | "_oos") from fit["g2"]["g2"][suf]: res_err, chi2, ndf, n_win, iters, conv, status."""
    rs = fit["g2"]["g2"][suf]
    get = lambda k, dflt: np.array([(r[k] if r else dflt) for r in rs])   # noqa: E731
    return {f"res_err_g2{suf}": get("res_err", fc.NAN), f"chi2_g2{suf}": get("chi2", fc.NAN), f"ndf_g2{suf}": get("ndf", 0),
            f"n_win_g2{suf}": get("n_win", 0), f"iter_g2{suf}": get("iters", 0), f"conv_g2{suf}": get("conv", False).astype(int),
            f"fit_status{suf}": np.array([(r["status"] if r else "empty") for r in rs])}


def module_rows(rt: fc.RT, method: str = "gauss2s") -> list[dict]:
    rows = []
    for source, mod in (("job", job_merged(rt) if rt.runs else None), ("stage2", rt.stage2_merged())):
        if mod is None:
            continue
        fit = fit_hists_both(mod, method)
        ep = np.asarray(mod["ep_mod"], float)
        names = np.asarray(mod["modules"]).astype(str)
        res = lambda f, suf: 100 * f["sigma" + suf] / (ep + f["mu_x" + suf])   # noqa: E731
        cols = dict(rt=rt.rt, source=source, chain=chain_label(rt, source), module=names, watch=fc.watch_flags(names).astype(int), ep_mod=ep,
                    fit=method, N=mod["n_pool_mod"], mu_x=fit["mu_x"], sigma=fit["sigma"], res_pct=res(fit, ""),
                    mu_x_oos=fit["mu_x_oos"], sigma_oos=fit["sigma_oos"], res_pct_oos=res(fit, "_oos"),
                    res_pct_cb=res(fit["cb"], ""), res_pct_cb_oos=res(fit["cb"], "_oos"), res_pct_g2=res(fit["g2"], ""), res_pct_g2_oos=res(fit["g2"], "_oos"),
                    **_g2cols(fit, "_oos", len(names)),
                    status="ok" if np.asarray(mod["edges_mod"]).size else "no_ep")
        rows += fc.table_rows(cols, len(names))
    return rows


def table21_rows(rt: fc.RT, sources=("job", "stage2")) -> list[dict]:
    BM = fc.analysis()[2]
    rows = []
    for source, src in (("job", rt.rows("energy_run") if rt.runs else []), ("stage2", rt.stage2_rows())):
        if source not in sources:
            continue
        runs = [r for r in src if r["kind"] == "run"]
        for r in runs:
            rows.append({"kind": "run", "rt": rt.rt, "source": source, "chain": chain_label(rt, source), "run": r.get("run", ""), "chunk": r.get("chunk", ""),
                         "status": r.get("status", ""),
                         "calib": fc.calib_text(rt.calib.get(int(fc.fl(r.get("run"))))) if source == "job" else "", **{c: fc.fl(r.get(c)) for c in RUN_COLS}})
        sp = [r for r in src if r["kind"] == "split" and r.get("status", "ok") != "no_ep"]
        if runs:
            tot = {"kind": "rt", "rt": rt.rt, "source": source, "chain": chain_label(rt, source), "run": "", "chunk": "", "n_runs": len(runs),
                   "n_splits": len(sp), "n_pool": sum(fc.fl(r["n_pool"]) for r in sp)}
            for q in ("res_cb_oos", "res_cb", "res_g2_oos", "res_g2", "sep_pi_oos", "sep_pi", "yield_pct"):
                tot[q], tot[q + "_se"] = BM.mean_se([fc.fl(r.get(q)) for r in sp])
            sts = {r["status"] for r in runs}
            tot["status"] = "ok" if sts == {"ok"} else ",".join(sorted(sts))
            rows.append(tot)
    return rows


def main():
    def extra(ap):
        ap.add_argument("--stage2-table", action="store_true", help="write only the stage-2 Table 21 (kind table21_stage2)")
        ap.add_argument("--module-fit", choices=("cb", "gauss2s"), default="gauss2s", help="per-module energy fit: iterated Gaussian +-2 sigma (default) or Crystal Ball")

    a = fc.cli_args(__doc__, chain=True, extra=extra)
    try:
        rts = fc.load_all(a.out_tree, chain=a.chain)
    except fc.ProvenanceError as e:
        sys.exit(f"refused: {e}")
    for rt in rts:
        if a.stage2_table:
            if rt.chunks:
                print(fc.write_table(a.out_dir, rt, a.tag, "table21_stage2" + ("_v4" if a.chain == "v4" else ""), table21_rows(rt, ("stage2",)), chain=rt.chain))
            continue
        t21 = table21_rows(rt)
        sfx = "_v4" if a.chain == "v4" else ""
        for kind, rows in (("energy_module", module_rows(rt, a.module_fit)), ("table21", t21)):
            print(fc.write_table(a.out_dir, rt, a.tag, kind + sfx, rows, chain=rt.chain))
        for r in t21:
            if r["kind"] == "run":
                print(f"  {rt.rt} run {r['run']} chunk {r['chunk'] or '-'} [{r['source']}] {r['status']}: res_cb_oos = {r['res_cb_oos']:.4f} +- "
                      f"{r['res_cb_oos_se']:.4f} %, n_splits {r['n_splits']:.0f}")


if __name__ == "__main__":
    main()
