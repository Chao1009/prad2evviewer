#!/usr/bin/env python3
"""scan_summary.py -- run-to-run stability and key-result summary of one farm pass-1 run type, from the F3 tables of local/{fit_energy,fit_time,rates}.py.
Writes stability_runs_<date>.tsv, stability_fits_<date>.tsv, stability_<date>.pdf into --out-dir and prints the numbers used in the summary md.
Usage: scan_summary.py --rt 0p73GeV_H2 --out-dir out/local_pass1_20261219_0p73GeV_H2_22runs --date 20261226 [--exclude 24597 24645]
  --exclude: runs left out of the second ("excl_<runs>") constant fit (anomalous runs; pulls are still reported).  PbWO4 only, as the tables are.
  Per-split central Gaussian +-2 sigma (BM res_g2_oos, columns res_g2_oos[_se] of table21; since 20261230 also in the stability products): the central
  Crystal Ball value (res_cb_oos, Table 21 definition) is unchanged; the Gaussian is listed alongside it.  Per-module section (energy_module since
  20261230, `fit` column = gauss2s default): per-module median / range of the table's fit and of the Crystal Ball (res_pct_cb_oos) side by side, and the
  number of modules whose gauss2s value differs from the CB by more than 3 x the gauss2s error (res_err_g2_oos).
  Manifest flags (since 20261229): the table21 `calib` column (fit_energy.py: manifest calib flags of the run) drops runs with poscorr skipped, gains unity or a
  failed report from every resolution fit and mean (value and pull NaN), and the runs whose e-p or all-hits time sample is empty (status not ok / n = 0)
  are dropped from that timing table; both lists are printed ("NOTE ...") and written to notes_<date>.txt.  Older table21 files without the column: no flags.
(Promoted from the untracked stability_summary.py of the 0.73 GeV 22-run set; with --rt 0p73GeV_H2 --exclude 24597 24645 the outputs are identical.)
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc   # noqa: E402  (calib_bad)

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--rt", required=True)
ap.add_argument("--out-dir", type=Path, required=True)
ap.add_argument("--date", required=True)
ap.add_argument("--exclude", type=int, nargs="*", default=[])
A = ap.parse_args()
D, DATE, RT, EXCL = A.out_dir, A.date, A.rt, tuple(A.exclude)
EXTAG = "excl_" + "_".join(map(str, EXCL)) if EXCL else "excl_none"
rd = lambda n: pd.read_csv(D / f"farm_scan_{RT}_{n}_{DATE}.tsv", sep="\t", comment="#")
t21, trun, tmod, emod, rrun, rmod, rsl = (rd(n) for n in ("table21", "time_run", "time_module", "energy_module", "rates_run", "rates_module", "rates_slice"))

runs = sorted(int(r) for r in rrun[rrun.kind == "run"].run)
tab = pd.DataFrame({"run": runs}).set_index("run")
a = t21[t21.kind == "run"].set_index(t21[t21.kind == "run"].run.astype(int))
tab["res_cb_oos"], tab["res_cb_oos_se"] = a.res_cb_oos, a.res_cb_oos_se
HAVE_G2 = "res_g2_oos" in a and a.res_g2_oos.notna().any()
if HAVE_G2:
    tab["res_g2_oos"], tab["res_g2_oos_se"] = a.res_g2_oos, a.res_g2_oos_se
NOTES = []
calib = a["calib"].fillna("") if "calib" in a else pd.Series("", index=a.index)
bad = sorted(int(r) for r in a.index if r in tab.index and fc.calib_bad(calib[r]))
for r in bad:
    NOTES.append(f"NOTE run {r}: calibration flags {calib[r]} -> excluded from all resolution fits and means (status {a.status[r]})")
    tab.loc[r, ["res_cb_oos", "res_cb_oos_se"] + (["res_g2_oos", "res_g2_oos_se"] if HAVE_G2 else [])] = np.nan
for r in sorted(int(r) for r in a.index if r in tab.index and calib[r] == "report=unknown"):
    NOTES.append(f"NOTE run {r}: calib flag report=unknown (flag file unreadable); energy rows present, kept in the resolution fits")
for s in ("all", "ep"):
    b = trun[trun["sample"] == s].set_index("run")
    tab[f"t_{s}"], tab[f"t_{s}_err"], tab[f"t_{s}_n"] = b.sig_core_ps, b.err_core_ps, b.n
    st_of = lambda r: b.status.get(r, "missing") if "status" in b else "ok"   # noqa: E731  (older tables: judged by the values)
    empty = [int(r) for r in tab.index if st_of(r) != "ok" or not (np.isfinite(tab.loc[r, f"t_{s}"]) and np.isfinite(tab.loc[r, f"t_{s}_err"]) and tab.loc[r, f"t_{s}_n"] > 0)]
    for r in empty:
        st = st_of(r)
        NOTES.append(f"NOTE run {r}: no {'e-p' if s == 'ep' else 'all-hits'} time sample (status {st}) -> excluded from the {s} timing fits and means")
        tab.loc[r, [f"t_{s}", f"t_{s}_err"]] = np.nan
b = rrun[rrun.kind == "run"].set_index(rrun[rrun.kind == "run"].run.astype(int))
tab["n_kept"] = b.n_kept
for q in ("f_any", "f1", "f2", "f3", "cut", "k2"):
    tab[f"{q}_pct"], tab[f"{q}_err"] = b[f"{q}_pct"], (b[f"{q}_hi"] - b[f"{q}_lo"]) / 2   # Wilson 68 % half width


def constfit(x, e, labels, excl=()):
    """weighted-mean constant fit; returns dict, pulls (x-mean)/e per run, outliers |pull|>3.  excl = runs left out of the fit (pulls still reported)."""
    x, e = np.asarray(x, float), np.asarray(e, float)
    ok = np.isfinite(x) & np.isfinite(e) & (e > 0) & ~np.isin(labels, list(excl))
    w = 1 / e[ok] ** 2
    m = np.sum(w * x[ok]) / np.sum(w); se = np.sqrt(1 / np.sum(w))
    chi2 = np.sum(w * (x[ok] - m) ** 2); ndf = int(ok.sum()) - 1
    pull = (x - m) / e
    return dict(mean=m, se=se, chi2=chi2, ndf=ndf, red=chi2 / ndf, scaled_se=se * np.sqrt(max(chi2 / ndf, 1))), pull


labels = np.array(runs)
quant = [("central e-p sigma_E/E oos (%)", "res_cb_oos", "res_cb_oos_se")] + ([("central e-p sigma_E/E oos, Gaussian 2 sigma (%)", "res_g2_oos", "res_g2_oos_se")] if HAVE_G2 else []) + [("time all sigma_core (ps)", "t_all", "t_all_err"),
         ("time e-p sigma_core (ps)", "t_ep", "t_ep_err"), ("exotic f_any rate (%)", "f_any_pct", "f_any_err"),
         ("pile-up cut rate (%)", "cut_pct", "cut_err"), ("pile-up k>=2 rate (%)", "k2_pct", "k2_err")]
fits = []
for name, v, e in quant:
    for tag, excl in (("all", ()), (EXTAG, EXCL)):
        f, pull = constfit(tab[v], tab[e], labels, excl)
        out = [int(r) for r, p in zip(labels, pull) if np.isfinite(p) and abs(p) > 3 and r not in excl]
        fits.append(dict(quantity=name, fit_set=tag, n=f["ndf"] + 1, **f, outliers_3sigma=" ".join(map(str, out))))
        if tag == "all":
            tab[v + "_pull"] = pull
fits = pd.DataFrame(fits)
(D / f"notes_{DATE}.txt").write_text("\n".join(NOTES) + ("\n" if NOTES else ""))
print("\n".join(NOTES) if NOTES else "NOTE no run flagged by manifest calib flags or empty time samples")
fits.to_csv(D / f"stability_fits_{DATE}.tsv", sep="\t", index=False, float_format="%.6g")
tab.reset_index().to_csv(D / f"stability_runs_{DATE}.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(fits.to_string())
print(tab[[c for c in tab.columns if c.endswith("_pull")]].round(1).to_string())

# ---------------- per-module summaries
rng = np.random.default_rng(1)
def boot_median(x, n=2000):
    x = np.asarray(x); return np.median(x), np.std([np.median(rng.choice(x, len(x))) for _ in range(n)])
e = emod[emod.N > 0]
FIT = str(e["fit"].iloc[0]) if "fit" in e and len(e) else "cb"          # tables before 20261230: Crystal Ball
if "fit_status_oos" in e and FIT == "gauss2s":
    nc = e[e.fit_status_oos == "nonconv"]
    print(f"ENERGY modules, fit {FIT}: {len(nc)} not converged (flagged in the table, last-iteration values kept in the numbers below): {' '.join(nc.module)}")
    e = e[e.fit_status_oos.isin(["ok", "nonconv"])]
e = e[np.isfinite(e.res_pct_oos)]
m, s = boot_median(e.res_pct_oos)
wm = np.sum(e.N * e.res_pct_oos) / e.N.sum()
print(f"\nENERGY modules: {len(e)} PbWO4 modules with e-p fit; median res_oos {m:.3f} +- {s:.3f} (bootstrap over modules) %, N-weighted mean {wm:.3f} %, "
      f"range {e.res_pct_oos.min():.2f}-{e.res_pct_oos.max():.2f}, N total {e.N.sum()}")
cen = e.sort_values("N", ascending=False).head(25)
mc, sc = boot_median(cen.res_pct_oos)
print(f"  25 highest-N modules: median {mc:.3f} +- {sc:.3f} %, range {cen.res_pct_oos.min():.2f}-{cen.res_pct_oos.max():.2f}")
e = e.assign(res_err_approx=e.res_pct_oos / np.sqrt(2 * e.N))     # Gaussian-limit sigma error: sigma/sqrt(2N); the table has no per-module error
if "res_pct_cb_oos" in e:
    d = e[np.isfinite(e.res_pct_cb_oos) & (e.res_err_g2_oos > 0)]
    mcb, scb = boot_median(d.res_pct_cb_oos); mg, sg = boot_median(d.res_pct_g2_oos)
    dd = d.res_pct_g2_oos - d.res_pct_cb_oos
    print(f"  CB vs gauss2s on the {len(d)} modules with both: median CB {mcb:.3f} +- {scb:.3f} %, range {d.res_pct_cb_oos.min():.2f}-{d.res_pct_cb_oos.max():.2f}; "
          f"gauss2s {mg:.3f} +- {sg:.3f} %, range {d.res_pct_g2_oos.min():.2f}-{d.res_pct_g2_oos.max():.2f}; median shift (g2 - CB) {dd.median():+.3f} %, "
          f"modules |g2 - CB| > 3 x err(g2): {int((dd.abs() > 3 * d.res_err_g2_oos).sum())} of {len(d)}, median g2 error {d.res_err_g2_oos.median():.3f} %, median chi2/ndf (g2) "
          f"{(d.chi2_g2_oos / d.ndf_g2_oos).median():.1f}")
    top = d.assign(dd=dd, pull=dd / d.res_err_g2_oos).reindex(dd.abs().sort_values(ascending=False).index).head(8)
    print("  most affected (g2 - CB, % / pull): " + "; ".join(f"{r.module} {r.dd:+.3f} ({r.pull:+.1f} s; CB {r.res_pct_cb_oos:.3f}, g2 {r.res_pct_g2_oos:.3f})" for r in top.itertuples()))
print(f"  approx per-module stat error res/sqrt(2N): median {e.res_err_approx.median():.3f} %, range {e.res_err_approx.min():.3f}-{e.res_err_approx.max():.3f}")
for s_ in ("all", "ep"):
    t = tmod[(tmod["sample"] == s_) & (tmod.status == "ok")]
    m, s = boot_median(t.sig_core_ps)
    wm = np.sum(t.sig_core_ps / t.err_core_ps ** 2) / np.sum(1 / t.err_core_ps ** 2)
    print(f"TIME modules {s_}: {len(t)} modules, median sigma_core {m:.2f} +- {s:.2f} ps (bootstrap), err-weighted mean {wm:.2f} ps, range {t.sig_core_ps.min():.1f}-{t.sig_core_ps.max():.1f}, "
          f"median per-module fit err {t.err_core_ps.median():.2f} ps")
rm = rmod[rmod.n_kept > 0]
print(f"RATES modules with kept channels: {len(rm)}; f_any median {rm.f_any_pct.median():.4f} %, max {rm.f_any_pct.max():.3f} % ({rm.loc[rm.f_any_pct.idxmax(), 'module']}); "
      f"k2 median {rm.k2_pct.median():.2f} %, cut median {rm.cut_pct.median():.3f} %")
w = rm[rm.watch == 1]
print(w[["module", "n_kept", "f_any_n", "f_any_pct", "f_any_lo", "f_any_hi", "k2_pct", "cut_pct"]].to_string())
print(rm.sort_values("f_any_pct", ascending=False).head(6)[["module", "n_kept", "f_any_n", "f_any_pct", "f_any_lo", "f_any_hi"]].to_string())
big = rm[rm.n_kept >= 100000]
print(f"  modules with >=1e5 kept: {len(big)}; median f_any {big.f_any_pct.median():.4f} %")

# ---------------- pile-up energy dependence
sl = rsl[rsl.kind == "rt"].sort_values("slice")
print(f"\nPILE-UP vs energy slice (merged {len(runs)} runs; k2 = k>=2 pulses, cut = PR cut pile-up; Wilson 68 %):")
for _, r in sl.iterrows():
    print(f"  {r.e_lo_MeV:6.0f}-{r.e_hi_MeV:6.0f} MeV  n={int(r.n_kept):>10d}  k2 {r.k2_pct:7.3f} [{r.k2_lo:.3f},{r.k2_hi:.3f}]  cut {r.cut_pct:7.3f} [{r.cut_lo:.3f},{r.cut_hi:.3f}] "
          f"f_any(f1..f5 pct sum) {r.f1_pct + r.f2_pct + r.f3_pct + r.f4_pct + r.f5_pct:.4f}")
sr = rsl[rsl.kind == "run"].copy(); sr["run"] = sr.run.astype(int)
print(f"slice-wise constant fits over runs (excl {", ".join(map(str, EXCL))}), cut_pct and k2_pct:")
for s in range(1, 5):
    for q in ("cut", "k2"):
        d = sr[sr.slice == s].set_index("run").reindex(runs)
        f, pull = constfit(d[f"{q}_pct"], (d[f"{q}_hi"] - d[f"{q}_lo"]) / 2, labels, EXCL)
        print(f"  slice {s} {q}: mean {f['mean']:.3f} +- {f['se']:.3f}, chi2/ndf {f['chi2']:.1f}/{f['ndf']}, outliers {[int(r) for r, p in zip(labels, pull) if abs(p) > 3 and r not in EXCL]}")

# ---------------- PDF
def panel(ax, v, e, ylabel, fit_row, logy=False):
    x = tab.index.values; y, er = tab[v].values, tab[e].values
    ax.errorbar(range(len(x)), y, er, fmt="o", ms=4, capsize=2)
    f = fit_row
    ax.axhline(f["mean"], color="k", lw=1); ax.axhspan(f["mean"] - f["se"], f["mean"] + f["se"], color="k", alpha=.15)
    ax.set_xticks(range(len(x))); ax.set_xticklabels(x, rotation=90, fontsize=7); ax.set_ylabel(ylabel)
    ax.set_title(f"{f['quantity']}: mean {f['mean']:.4g}+-{f['se']:.2g}, chi2/ndf {f['chi2']:.1f}/{f['ndf']}", fontsize=9)
    if logy:
        ax.set_yscale("log")
    for i, (yy, p) in enumerate(zip(y, tab[v + "_pull"].values)):
        if np.isfinite(p) and abs(p) > 3:
            ax.annotate(f"{p:+.0f}s", (i, yy), fontsize=6, color="r", xytext=(2, 4), textcoords="offset points")

with PdfPages(D / f"stability_{DATE}.pdf") as pdf:
    fig, ax = plt.subplots((len(quant) + 1) // 2, 2, figsize=(14, 4.7 * ((len(quant) + 1) // 2)))
    fa = fits[fits.fit_set == "all"].set_index("quantity")
    for a_ in ax.ravel()[len(quant):]:
        a_.axis("off")
    for a_, (name, v, e_) in zip(ax.ravel(), quant):
        panel(a_, v, e_, name, fa.loc[name].to_dict() | {"quantity": name}, logy=v in ("f_any_pct",))
    fig.suptitle(f"{RT}, {len(runs)} farm runs: run-to-run stability (line: weighted constant fit over all runs; red: >3 sigma pulls)")
    fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    fig, ax = plt.subplots(1, 2, figsize=(14, 6))
    xc = np.sqrt(np.where(np.isfinite(sl.e_hi_MeV), sl.e_hi_MeV, 4500) * sl.e_lo_MeV)
    for q, c in (("k2", "C0"), ("cut", "C1")):
        ax[0].errorbar(xc, sl[f"{q}_pct"], [sl[f"{q}_pct"] - sl[f"{q}_lo"], sl[f"{q}_hi"] - sl[f"{q}_pct"]], fmt="o-", color=c, label={"k2": "k>=2 pulses", "cut": "PR cut pile-up"}[q])
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("channel energy (MeV, slice centre)"); ax[0].set_ylabel("rate (%), 68 % Wilson")
    ax[0].set_title(f"merged {len(runs)} runs (small n at high E)"); ax[0].legend()
    for s in range(1, 5):
        d = sr[sr.slice == s].set_index("run").reindex(runs)
        ax[1].errorbar(range(len(runs)), d.cut_pct, [d.cut_pct - d.cut_lo, d.cut_hi - d.cut_pct], fmt="o-", ms=3, label=f"{sl.e_lo_MeV.iloc[s]:.0f}-{sl.e_hi_MeV.iloc[s]:.0f} MeV")
    ax[1].set_xticks(range(len(runs))); ax[1].set_xticklabels(runs, rotation=90, fontsize=7); ax[1].set_yscale("log"); ax[1].set_ylabel("PR cut pile-up rate (%)")
    ax[1].set_title("per run, energy slices"); ax[1].legend(fontsize=7)
    fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
print("written", D / f"stability_{DATE}.pdf")

# ---------------- run-to-run summary (normal runs = all runs with data except --exclude); numbers quoted in the summary md
print("\nRUN SUMMARY (normal runs: with data, not in --exclude)")
nm = tab[(tab.n_kept > 0) & ~tab.index.isin(EXCL)]
b = rrun[rrun.kind == "run"].set_index(rrun[rrun.kind == "run"].run.astype(int)).loc[nm.index]


def wilson(k, n, z=1.0):
    k, n = float(k), float(n)
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - h), 100 * (c + h)


print(f"  {len(nm)} runs, n_kept {int(b.n_kept.sum())}")
for q in ("f_any", "f1", "f2", "f3", "f4", "f5", "cut", "k2"):
    p, lo, hi = wilson(b[f"{q}_n"].sum(), b.n_kept.sum())
    v = b[f"{q}_pct"]
    print(f"  {q:6s} merged {p:.4f} [{lo:.4f}, {hi:.4f}] %; run-to-run mean {v.mean():.4f} +- {v.std(ddof=1) / np.sqrt(len(v)):.4f} (SE of values), rms {v.std(ddof=1):.4f}, min {v.min():.4f}, max {v.max():.4f}")
for name, v in (("central sigma_E/E oos (%)", "res_cb_oos"),) + ((("central sigma_E/E oos, Gaussian 2 sigma (%)", "res_g2_oos"),) if HAVE_G2 else ()) + (("time all (ps)", "t_all"), ("time e-p (ps)", "t_ep")):
    x = nm[v].dropna(); x = x[np.isfinite(x)]
    print(f"  {name}: {len(x)} runs, unweighted mean {x.mean():.4f} +- {x.std(ddof=1) / np.sqrt(len(x)):.4f}, rms {x.std(ddof=1):.4f}, min {x.min():.3f} (run {x.idxmin()}), max {x.max():.3f} (run {x.idxmax()})")
rm_ = rmod[rmod.n_kept >= 100000].sort_values("f_any_pct", ascending=False).head(5)
print("  hottest modules (>=1e5 kept):", "; ".join(f"{r.module} {r.f_any_pct:.3f} [{r.f_any_lo:.3f}, {r.f_any_hi:.3f}] % (n {int(r.n_kept)})" for r in rm_.itertuples()))
