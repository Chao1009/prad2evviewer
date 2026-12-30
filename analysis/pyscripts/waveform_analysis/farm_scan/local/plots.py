#!/usr/bin/env python3
"""plots.py -- one PDF per run type from the F3 tables (package F3; no plots are made on the farm).

Inputs : the tables written by fit_energy.py, fit_time.py and rates.py in <out-dir> (run those first; the newest date is used), the module
         geometry of hycal_module_map.py (PbWO4 only).
Output : <out-dir>/farm_scan_<rt>_<date>.pdf, pages: (1) energy and time resolution vs run, (2) rates vs run (exotic f1..f5, cut / k >= 2,
         kept channels per event, dead modules), (3) pile-up per P12 slice (per run and merged, Wilson bars; small-n slices open markers),
         (4) per-module maps (energy resolution, time sigma_core, f_any rate, occupancy relative to the median; watch-list modules outlined red).
         Empty-target run types (no e-p rows) give pages with the e-p panels labelled empty.
Usage: plots.py <out tree> [--tag T] [--out-dir D]
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.collections import PatchCollection  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402

sys.path.insert(0, str(fc.WA))
import hycal_module_map as hmm  # noqa: E402

plt.rcParams.update({"font.size": 14, "axes.labelsize": 16, "axes.labelweight": "bold", "axes.titlesize": 18, "axes.titleweight": "bold",
                     "xtick.labelsize": 13, "ytick.labelsize": 13, "legend.fontsize": 12, "lines.linewidth": 2, "lines.markersize": 8,
                     "pdf.fonttype": 42, "figure.dpi": 100})
COL = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]


def col(rows, key):
    return np.array([fc.fl(r.get(key)) for r in rows])


def sel(rows, **kw):
    return [r for r in rows if all(r.get(k) == str(v) for k, v in kw.items())]


def _runs(rows):
    return col(rows, "run")


def _empty(ax, msg="no data"):
    ax.text(0.5, 0.5, msg, ha="center", va="center", transform=ax.transAxes, fontsize=16, fontweight="bold")


def page_resolution(rt, t21, trun):
    fig, ax = plt.subplots(1, 2, figsize=(16, 7))
    for source, mk, fill in (("job", "o", True), ("stage2", "s", False)):
        rr = [r for r in sel(t21, kind="run", source=source) if np.isfinite(fc.fl(r["res_cb_oos"]))]
        if rr:
            ax[0].errorbar(_runs(rr), col(rr, "res_cb_oos"), col(rr, "res_cb_oos_se"), fmt=mk, mfc=None if fill else "none", capsize=4,
                           label=f"res_cb_oos ({source})")
    if ax[0].lines:
        ax[0].legend()
    else:
        _empty(ax[0], "no e-p energy rows")
    ax[0].set(xlabel="run", ylabel="sigma_E / E (%)", title=f"{rt}: energy resolution (CB, oos)")
    for s, c in (("all", COL[0]), ("ep", COL[1])):
        rr = sel(trun, sample=s)
        rr = [r for r in rr if np.isfinite(fc.fl(r["sig_core_ps"]))]
        if rr:
            ax[1].errorbar(_runs(rr), col(rr, "sig_core_ps"), col(rr, "err_core_injob_ps"), fmt="o", color=c, capsize=4, label=f"{s} (binned)")
            ax[1].plot(_runs(rr), col(rr, "sig_core_injob_ps"), "x", color=c, ms=12, label=f"{s} (in-job)")
    if ax[1].lines:
        ax[1].legend()
    else:
        _empty(ax[1])
    ax[1].set(xlabel="run", ylabel="sigma_core (ps)", title=f"{rt}: time resolution")
    fig.tight_layout()
    return fig


def page_rates(rt, rrun):
    fig, ax = plt.subplots(2, 2, figsize=(16, 12))
    runs = sel(rrun, kind="run")
    x = _runs(runs)

    def band(a, name, c, label):
        y, lo, hi = (col(runs, f"{name}_{q}") for q in ("pct", "lo", "hi"))
        a.errorbar(x, y, [np.maximum(y - lo, 0), np.maximum(hi - y, 0)], fmt="o-", color=c, capsize=3, label=label)

    for i in range(1, 6):
        band(ax[0, 0], f"f{i}", COL[(i - 1) % len(COL)], f"f{i}")
    ax[0, 0].set(yscale="log", ylabel="rate per kept channel (%)", title="exotic f1..f5")
    band(ax[0, 1], "cut", COL[0], "cut pile-up")
    band(ax[0, 1], "k2", COL[1], "k >= 2")
    ax[0, 1].set(yscale="log", ylabel="rate per kept channel (%)", title="pile-up")
    ax[1, 0].plot(x, col(runs, "kept_per_event"), "o-")
    ax[1, 0].set(ylabel="kept channels per pass event", title="occupancy")
    ax[1, 1].plot(x, col(runs, "n_dead_modules"), "o-")
    ax[1, 1].set(ylabel="modules dead in >= 1 split", title="dead modules")
    for a in ax.flat:
        a.set_xlabel("run")
    for a in (ax[0, 0], ax[0, 1]):
        a.legend()
    fig.suptitle(f"{rt}: rates vs run (68 % Wilson)", fontsize=20, fontweight="bold")
    fig.tight_layout()
    return fig


def page_slices(rt, rsl):
    fig, ax = plt.subplots(1, 2, figsize=(16, 7))
    for a, name, ttl in ((ax[0], "cut", "cut pile-up"), (ax[1], "k2", "k >= 2")):
        for kind, run in [("run", r["run"]) for r in sel(rsl, kind="run", slice=0)] + [("rt", "")]:
            rows = sel(rsl, kind=kind, run=run)
            lo_e, hi_e = col(rows, "e_lo_MeV"), col(rows, "e_hi_MeV")
            hi_e = np.where(np.isfinite(hi_e), hi_e, 5000.0)
            xc = np.sqrt(lo_e * hi_e)
            y, lo, hi = (col(rows, f"{name}_{q}") for q in ("pct", "lo", "hi"))
            small = col(rows, "small_n") > 0
            c = "k" if kind == "rt" else None
            ln = a.errorbar(xc[~small], y[~small], [np.maximum(y - lo, 0)[~small], np.maximum(hi - y, 0)[~small]], fmt="o-" if kind == "rt" else "o:",
                            color=c, capsize=3, lw=3 if kind == "rt" else 1.5, label="rt merged" if kind == "rt" else f"run {run}")
            a.errorbar(xc[small], y[small], [np.maximum(y - lo, 0)[small], np.maximum(hi - y, 0)[small]], fmt="o", mfc="none",
                       color=ln[0].get_color(), capsize=3)
        a.set(xscale="log", xlabel="cluster energy E (MeV), slice centre", ylabel="rate per kept channel (%)", title=ttl)
        a.legend(ncol=2, fontsize=10)
    fig.suptitle(f"{rt}: pile-up per P12 energy slice (open: fewer than SMALL_N kept channels)", fontsize=18, fontweight="bold")
    fig.tight_layout()
    return fig


def _geo():
    import json
    return {e["n"]: e["geo"] for e in json.loads(hmm.MAP_FILE.read_text()) if e["t"] == "PbWO4"}


def draw_map(ax, geo, vals: dict, title, label, log=False):
    v = np.array([vals.get(n, np.nan) for n in geo])
    fin = np.isfinite(v) & ((v > 0) if log else True)
    lo, hi = (np.percentile(v[fin], [2, 98]) if fin.sum() > 2 else (0.0, 1.0))
    cmap = plt.get_cmap("viridis").with_extremes(bad="#dddddd")
    patches = [Rectangle((g["x"] - g["sx"] / 2, g["y"] - g["sy"] / 2), g["sx"], g["sy"]) for g in geo.values()]
    pc = PatchCollection(patches, cmap=cmap, edgecolor="#444444", linewidth=0.2)
    arr = np.ma.masked_invalid(np.where(fin, v, np.nan))
    pc.set_array(arr)
    if log and hi > lo > 0:
        from matplotlib.colors import LogNorm
        pc.set_norm(LogNorm(lo, hi))
    else:
        pc.set_clim(lo, hi)
    ax.add_collection(pc)
    for n in fc.WATCH:
        g = geo[n]
        ax.add_patch(Rectangle((g["x"] - g["sx"] / 2, g["y"] - g["sy"] / 2), g["sx"], g["sy"], fill=False, edgecolor="red", linewidth=2.5))
        ax.text(g["x"], g["y"] + g["sy"], n, color="red", fontsize=11, fontweight="bold", ha="center")
    r = max(max(abs(g["x"]) + g["sx"] / 2, abs(g["y"]) + g["sy"] / 2) for g in geo.values()) + 20
    ax.set(xlim=(-r, r), ylim=(-r, r), aspect="equal", xlabel="x (mm)", ylabel="y (mm)", title=title)
    cb = plt.colorbar(pc, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label(label, fontsize=14, fontweight="bold")


def page_maps(rt, emod, tmod, rmod):
    geo = _geo()
    fig, ax = plt.subplots(2, 2, figsize=(18, 17))
    e = {r["module"]: fc.fl(r["res_pct"]) for r in sel(emod, source="job")}
    t = {r["module"]: fc.fl(r["sig_core_ps"]) for r in sel(tmod, sample="all")}
    f = {r["module"]: fc.fl(r["f_any_pct"]) for r in rmod}
    o = {r["module"]: fc.fl(r["occ_rel_median"]) for r in rmod}
    meth = next((r.get("fit") for r in sel(emod, source="job") if r.get("fit")), "cb")           # tables before 20261230 carry no `fit` column: Crystal Ball
    draw_map(ax[0, 0], geo, e, "energy resolution (%s, in sample)" % ("Gaussian +-2 sigma" if meth == "gauss2s" else "CB"), "sigma_M / mu_M (%)")
    draw_map(ax[0, 1], geo, t, "time resolution (all clusters)", "sigma_core (ps)")
    draw_map(ax[1, 0], geo, f, "exotic rate f1..f5", "% of kept channels", log=True)
    draw_map(ax[1, 1], geo, o, "occupancy / rt median", "relative occupancy", log=True)
    fig.suptitle(f"{rt}: per-module maps (colour range 2-98 percentile, grey: no value, red: watch list)", fontsize=20, fontweight="bold")
    fig.tight_layout()
    return fig


def build_pdf(out_dir: Path, rt: str, date: str | None = None) -> Path:
    t = {k: fc.read_table(out_dir, rt, k) for k in ("table21", "time_run", "rates_run", "rates_slice", "energy_module", "time_module", "rates_module")}
    p = Path(out_dir) / fc.out_name(rt, "", "pdf", date)
    with PdfPages(p) as pdf:
        for fig in (page_resolution(rt, t["table21"], t["time_run"]), page_rates(rt, t["rates_run"]), page_slices(rt, t["rates_slice"]),
                    page_maps(rt, t["energy_module"], t["time_module"], t["rates_module"])):
            pdf.savefig(fig)
            plt.close(fig)
    return p


def main():
    a = fc.cli_args(__doc__)
    try:
        rts = [r.rt for r in fc.load_all(a.out_tree, quiet=True) if r.runs]
    except fc.ProvenanceError as e:
        sys.exit(f"refused: {e}")
    for rt in rts:
        print(build_pdf(a.out_dir, rt))


if __name__ == "__main__":
    main()
