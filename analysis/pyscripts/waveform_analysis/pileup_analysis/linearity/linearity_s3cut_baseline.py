#!/usr/bin/env python3
"""linearity_s3cut_baseline.py -- unit CUT of S4-S7 of the raw-peak vs fitted-integral linearity study (2026-11-19): how much do the two standing cuts remove, and do they change the S3 bend?

    export PRAD2_DATABASE_DIR=/Users/L00338853/work/PRad/prad2evviewer/database
    python3 linearity_s3cut_baseline.py

Cuts (linearity_s4s7_common.py): A 'chi2' = template-fit chi2/dof > 4 AND E < 100 MeV; B 'exo' = exclusive exotic category f1-f4 (f5 and unflagged stay); modes none / chi2 / exo / both (union).
E = integral x factor = A_main I_m x factor of the run's calibration file (pileup_rates.run_config(run)['calib'], 'factor'), no new calibration.
Part 1 removal fractions, percent of the kept PbWO4 population (k >= 1, A_main >= 10 ADC), 68 % Wilson intervals:
  chi2: EXACT counts of the full rawsum npz files (2 runs per run type, lc.RT_RUNS; keys ch_midx ch_k ch_a ch_chi2 ch_nclip ch_trunc_main), cached in cache/s3cut_pop_<rt>.npz (counts per class x integral stratum and per E
  range); the same fraction estimated from the stratified sample (wfrac, Kish n_eff Wilson) as a consistency check.  exo and union: weighted sample estimate only (exo flags: cache/exo_<rt>.npz, built by
  linearity_exo_flags.py with the uniform thresholds, exist for the sample rows only).  Also: among clean rows (k == 1, no overflow, main fit window complete), per integral stratum (EDGES), per E range.
Part 2 S3 baseline per selection: estimators() of linearity_s3_estimators with the S1 max noise (get_max_noise); per-stratum summ (clean rows, constant weight inside a stratum, so unweighted = weighted median);
  ranges 40-57, 57-82, 82-118, 120-250 and the reference 200-3000 by wsumm (population-weighted, weights stay the full-sample row_weights: a cut removes rows, it does not re-weight the survivors);
  dev = median(range) / median(ref of the SAME selection) - 1.  Difference mode - none: error from a PAIRED bootstrap (rows resampled within strata, the same resample for every mode, so the shared rows cancel); the unpaired
  quadrature sum is given in the note (conservative, the modes are nested).  Estimators shown: '0' raw peak, 'ii' 3-sample mean.
TSV: columns table, run_type, mode, quantity, lo, hi, n, value, err, note.  Percent quantities are in percent.  Asymmetric Wilson intervals: err = mean of the two sides, note gives '-lo +hi'.
  table pop_frac     quantity removed_pct_{exact|sample} (chi2: both; exo, both: sample); lo/hi = range of the stratum / E range (MeV) / nan; n = denominator rows (exact: population count; sample: sample rows, note n_eff);
                     note names the base: 'kept' (all kept PbWO4), 'clean' (k == 1 clean rows), 'stratum' (integral), 'E' (MeV).
  table bins         quantity median_est<e> (S3 per-stratum median of raw/integral, clean rows; err = bootstrap) and dev_pct_est<e>; 'none' reproduces linearity_S3_20261119.tsv (table bins).
  table range        quantity dev_pct_est<e> (lo, hi = integral range; n = rows) and, for the reference, median_est<e> (lo, hi = 200, 3000).
  table range_diff   quantity ddev_pct_est<e> = dev(mode) - dev(none), error from the paired bootstrap, note: unpaired error.
  table verdict      one line per run type and estimator in the note.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import linearity_s4s7_common as sc                       # noqa: E402
import linearity_s3_estimators as s3                     # noqa: E402
import numpy as np                                       # noqa: E402
import matplotlib.pyplot as plt                          # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages     # noqa: E402

lc = sc.lc
RTS, RT_LABEL, EDGES, CACHE = lc.RTS, lc.RT_LABEL, lc.EDGES, lc.CACHE
NB = EDGES.size - 1
EB = np.array([0.0, 20.0, 50.0, 100.0, 200.0, np.inf])      # E ranges (MeV)
EB_LAB = ["<20", "20-50", "50-100", "100-200", ">200"]
ESTS = ("0", "ii")
RANGES4 = s3.RANGES[:4]
HI = s3.HI
MODES_CUT = ("chi2", "exo", "both")
STAMP = sc.STAMP
COLM = {"none": "k", "chi2": "tab:blue", "exo": "tab:green", "both": "tab:red"}
HEADER = ["table", "run_type", "mode", "quantity", "lo", "hi", "n", "value", "err", "note"]
NPB = 100


# ------------------------------------------------------------------------------------------------------------ exact population counts
def population(rt):
    """Exact counts of the kept PbWO4 population from the rawsum npz files of rt (cached): dict tot, rej [2 (clean?), NB] and etot, erej [2, len(EB)-1] (class 0 = clean rows, 1 = rest)."""
    f = CACHE / f"s3cut_pop_{rt}.npz"
    if f.exists():
        z = np.load(f)
        return {k: z[k] for k in z.files}
    tot, rej = np.zeros((2, NB), np.int64), np.zeros((2, NB), np.int64)
    etot, erej = np.zeros((2, EB.size - 1), np.int64), np.zeros((2, EB.size - 1), np.int64)
    info = []
    for run in lc.RT_RUNS[rt]:
        S = lc.rt_setup(rt, run)
        z = S["npz"]
        mi = z["ch_midx"].astype(np.int64)
        k = z["ch_k"].astype(np.int64)
        a = z["ch_a"].astype(np.float64)
        amain = np.where(np.arange(a.shape[1])[None, :] < k[:, None], a, -1.0).max(axis=1)
        cand = S["pwo4"][mi] & (k >= 1) & (amain >= lc.KEEP_ADC)
        integ = amain * S["im"][mi]
        fac = sc.module_factor(run, S["names"])[mi]
        e = integ * np.where(fac > 0, fac, np.nan)
        chi2 = z["ch_chi2"]
        clean = (k == 1) & (z["ch_nclip"] == 0) & ~z["ch_trunc_main"].astype(bool)
        rj = (chi2 > sc.CHI2_CUT) & (e < sc.E_CUT_MEV)
        st = np.clip(np.searchsorted(EDGES, integ, side="right") - 1, 0, NB - 1)
        eb = np.clip(np.searchsorted(EB, e, side="right") - 1, 0, EB.size - 2)
        eok = np.isfinite(e)
        for c, mc in enumerate((clean, ~clean)):
            m = cand & mc
            tot[c] += np.bincount(st[m], minlength=NB)
            rej[c] += np.bincount(st[m & rj], minlength=NB)
            me = m & eok
            etot[c] += np.bincount(eb[me], minlength=EB.size - 1)
            erej[c] += np.bincount(eb[me & rj], minlength=EB.size - 1)
        info.append(int(cand.sum()))
        print(f"[cut] {rt} run {run}: kept PbWO4 {cand.sum()}, chi2-removed {(cand & rj).sum()}", flush=True)
    out = dict(tot=tot, rej=rej, etot=etot, erej=erej, per_run=np.array(info))
    np.savez_compressed(f, **out)
    return out


# ------------------------------------------------------------------------------------------------------------ fraction rows
def frow(tab, rt, mode, kind, lo, hi, n, pct, elo, ehi, note):
    tab.append(("pop_frac", rt, mode, kind, lo, hi, n, pct, 0.5 * (elo + ehi), f"{note}; Wilson68 -{elo:.4g} +{ehi:.4g}"))


def exact_row(tab, rt, kind, lo, hi, k, n, note):
    if n <= 0:
        tab.append(("pop_frac", rt, "chi2", kind, lo, hi, 0, np.nan, np.nan, note))
        return
    p, el, eh = sc.wilson(float(k), float(n))
    frow(tab, rt, "chi2", kind, lo, hi, int(n), 100 * p, 100 * el, 100 * eh, note)


def sample_row(tab, rt, mode, d, mask, base, lo, hi, note):
    p, el, eh, n, ne = sc.wfrac(mask, d["w"], base)
    if n == 0:
        tab.append(("pop_frac", rt, mode, "removed_pct_sample", lo, hi, 0, np.nan, np.nan, note))
        return None
    frow(tab, rt, mode, "removed_pct_sample", lo, hi, n, p, el, eh, f"{note}; n_eff {ne:.1f}")
    return p, el, eh


def fractions(rt, d, pop, tab, out):
    """Part 1 for one run type; out[rt] collects the headline numbers."""
    rej = {"chi2": d["rej_chi2"], "exo": d["rej_exo"], "both": d["rej_chi2"] | d["rej_exo"]}
    clean, x, e = d["clean"], d["integral"], d["e_mev"]
    o = out[rt] = {}
    # exact chi2
    exact_row(tab, rt, "removed_pct_exact", np.nan, np.nan, pop["rej"].sum(), pop["tot"].sum(), "base kept")
    exact_row(tab, rt, "removed_pct_exact", np.nan, np.nan, pop["rej"][0].sum(), pop["tot"][0].sum(), "base clean")
    p, el, eh = sc.wilson(float(pop["rej"].sum()), float(pop["tot"].sum()))
    o["chi2_exact"] = (100 * p, 100 * el, 100 * eh, int(pop["tot"].sum()))
    for b in range(NB):
        exact_row(tab, rt, "removed_pct_exact", EDGES[b], EDGES[b + 1], pop["rej"][:, b].sum(), pop["tot"][:, b].sum(), "base stratum")
        exact_row(tab, rt, "removed_pct_exact", EDGES[b], EDGES[b + 1], pop["rej"][0, b], pop["tot"][0, b], "base stratum clean")
    for j in range(EB.size - 1):
        exact_row(tab, rt, "removed_pct_exact", EB[j], EB[j + 1], pop["erej"][:, j].sum(), pop["etot"][:, j].sum(), "base E")
        exact_row(tab, rt, "removed_pct_exact", EB[j], EB[j + 1], pop["erej"][0, j], pop["etot"][0, j], "base E clean")
    # sample estimates
    for mode in MODES_CUT:
        o[mode + "_sample"] = sample_row(tab, rt, mode, d, rej[mode], None, np.nan, np.nan, "base kept")
        o[mode + "_clean"] = sample_row(tab, rt, mode, d, rej[mode], clean, np.nan, np.nan, "base clean")
        for b in range(NB):
            m = (d["stratum"] == b)
            sample_row(tab, rt, mode, d, rej[mode], m, EDGES[b], EDGES[b + 1], "base stratum")
            sample_row(tab, rt, mode, d, rej[mode], m & clean, EDGES[b], EDGES[b + 1], "base stratum clean")
        for j in range(EB.size - 1):
            m = np.isfinite(e) & (e >= EB[j]) & (e < EB[j + 1])
            o[(mode, j)] = sample_row(tab, rt, mode, d, rej[mode], m, EB[j], EB[j + 1], "base E")
            sample_row(tab, rt, mode, d, rej[mode], m & clean, EB[j], EB[j + 1], "base E clean")
    # overlap diagnostics
    both = d["rej_chi2"] & d["rej_exo"]
    o["overlap"] = sc.wfrac(both, d["w"])
    tab.append(("pop_frac", rt, "both", "overlap_chi2_and_exo_pct_sample", np.nan, np.nan, o["overlap"][3], o["overlap"][0], 0.5 * (o["overlap"][1] + o["overlap"][2]), "weighted, base kept"))


# ------------------------------------------------------------------------------------------------------------ S3 baseline per mode
def curves(rt, d, S, mmax):
    """res[mode][est] = dict(bins=[summ], ranges={rng: wsumm}, ref=wsumm); E are computed once on the full sample and subset per mode."""
    E = s3.estimators(d, S, mmax)
    x, cl, w, stt = d["integral"], d["clean"], d["w"], d["stratum"]
    res = {}
    for mode in sc.MODES:
        kp = d["keep"][mode]
        res[mode] = {}
        for est in ESTS:
            r = E[est] / x
            mr = kp & cl & (x >= HI[0]) & (x < HI[1])
            R = dict(ref=s3.wsumm(r[mr], w[mr], stt[mr]), bins=[], ranges={})
            for b in range(NB):
                lo, hi = EDGES[b], EDGES[b + 1]
                m = (x >= lo) & (x < hi) if b < NB - 1 else (x >= lo) & (x <= hi)
                R["bins"].append(s3.summ(r[kp & cl & m]))
            for rg in RANGES4:
                mm = kp & cl & (x >= rg[0]) & (x < rg[1])
                R["ranges"][rg] = s3.wsumm(r[mm], w[mm], stt[mm])
            res[mode][est] = R
    return res, E


def paired_boot(d, E, nb=NPB, seed=11):
    """Paired within-stratum bootstrap: dict[(mode, est, range)] -> array [nb] of dev = median(range) / median(ref) - 1 (all of the same selection)."""
    x, cl = d["integral"], d["clean"]
    rows = np.nonzero(cl & (x >= RANGES4[0][0]) & (x < HI[1]))[0]
    rows = rows[np.argsort(d["stratum"][rows], kind="stable")]
    st = d["stratum"][rows]
    u, first, cnt = np.unique(st, return_index=True, return_counts=True)
    start, count = np.repeat(first, cnt), np.repeat(cnt, cnt)
    xx, ww = x[rows], d["w"][rows]
    rr = {e: E[e][rows] / xx for e in ESTS}
    kp = {m: d["keep"][m][rows] for m in sc.MODES}
    rgs = RANGES4 + [HI]
    rng = np.random.default_rng(seed)
    out = {(m, e, g): np.empty(nb) for m in sc.MODES for e in ESTS for g in RANGES4}
    for b in range(nb):
        ix = start + np.minimum((rng.random(rows.size) * count).astype(np.int64), count - 1)
        xb, wb = xx[ix], ww[ix]
        memb = [(xb >= g[0]) & (xb < g[1]) for g in rgs]
        for m in sc.MODES:
            km = kp[m][ix]
            for e in ESTS:
                rb = rr[e][ix]
                med = []
                for mb in memb:
                    s = km & mb & np.isfinite(rb)
                    med.append(s3.wquant(rb[s], wb[s], [0.5])[0] if s.sum() >= s3.MIN_N else np.nan)
                for gi, g in enumerate(RANGES4):
                    out[(m, e, g)][b] = med[gi] / med[-1] - 1.0
    return out


# ------------------------------------------------------------------------------------------------------------ pages
def text_page(pdf, title, lines, size=7.4):
    s3.draw_text(pdf, title, lines, size)


def pe(p, el, eh, w=6):
    return f"{p:{w}.2f} (-{el:.2f} +{eh:.2f})" if np.isfinite(p) else "n/a"


def fig_curves(pdf, est, res, rts_ok):
    fig, axs = plt.subplots(2, 2, figsize=(15, 9.5), sharex=True)
    gx = np.sqrt(EDGES[:-1] * EDGES[1:])
    for ax, rt in zip(axs.ravel(), RTS):
        for mode in ("chi2", "exo", "none", "both"):
            R = res[rt][mode][est]
            ref = R["ref"]["med"]
            y = np.array([o["med"] for o in R["bins"]]) / ref
            ey = np.array([np.hypot(o["err"] / ref, o["med"] * R["ref"]["err"] / ref ** 2) for o in R["bins"]])
            if mode in ("none", "both"):
                ax.errorbar(gx * (1.02 if mode == "both" else 1.0), y, ey, fmt="o-" if mode == "none" else "s-", color=COLM[mode], ms=3.5, lw=1.3, capsize=2, label=sc.MODE_LABEL[mode], zorder=3 if mode == "both" else 2)
            else:
                ax.plot(gx, y, "-", color=COLM[mode], lw=0.8, label=sc.MODE_LABEL[mode] + " (only)")
        ax.axhline(1, color="grey", lw=0.6)
        ax.axvspan(*HI, color="grey", alpha=0.08)
        ax.set_xscale("log")
        ax.set_xlim(38, 4e3)
        ax.set_ylim(0.9, 1.75)
        ax.set_title(RT_LABEL[rt] + f"   ({s3.EST_NAME[est]})")
        ax.set_ylabel("median raw/integral, / ref (200-3000, same selection)")
        ax.grid(alpha=0.3)
    for ax in axs[1]:
        ax.set_xlabel("integral = A_main I_m (ADC x samples)")
    axs[0, 0].legend(fontsize=8, loc="upper right")
    fig.suptitle(f"S3 ratio vs integral, clean rows, per-stratum median (error bars: bootstrap, ref error included); no cut vs both cuts, chi2-only and exo-only thin; estimator {est}", fontsize=11)
    pdf.savefig(fig)
    plt.close(fig)


def fig_removal(pdf, pops, data):
    fig, axs = plt.subplots(2, 2, figsize=(15, 9.5), sharex=True)
    gx = np.sqrt(EDGES[:-1] * EDGES[1:])
    for ax, rt in zip(axs.ravel(), RTS):
        d, pop = data[rt], pops[rt]
        p, lo, hi = zip(*[sc.wilson(float(pop["rej"][:, b].sum()), float(pop["tot"][:, b].sum())) for b in range(NB)])
        p, lo, hi = 100 * np.array(p), 100 * np.array(lo), 100 * np.array(hi)
        ax.errorbar(gx, p, [np.maximum(lo, 0), np.maximum(hi, 0)], fmt="o-", color=COLM["chi2"], ms=3.5, capsize=2, label="chi2 cut, exact counts (all kept rows)")
        for mode, key, mk in (("chi2", "rej_chi2", "x"), ("exo", "rej_exo", "^"), ("both", None, "s")):
            m = d["rej_chi2"] | d["rej_exo"] if key is None else d[key]
            v = [sc.wfrac(m, d["w"], d["stratum"] == b) for b in range(NB)]
            ax.errorbar(gx * (1.03 if mode != "chi2" else 0.97), [t[0] for t in v], [np.maximum([t[1] for t in v], 0), np.maximum([t[2] for t in v], 0)], fmt=mk + ":" if mode != "chi2" else mk, color=COLM[mode], ms=4, lw=0.8, capsize=1.5,
                        label={"chi2": "chi2, sample estimate", "exo": "exo, sample (weighted)", "both": "union, sample (weighted)"}[mode], alpha=0.85)
        ax.set_xscale("log")
        ax.set_yscale("symlog", linthresh=1.0)
        ax.set_ylim(0, 110)
        ax.set_title(RT_LABEL[rt])
        ax.set_ylabel("removed, % of kept rows of the stratum (68 % Wilson)")
        ax.grid(alpha=0.3)
    for ax in axs[1]:
        ax.set_xlabel("integral = A_main I_m (ADC x samples)")
    axs[0, 0].legend(fontsize=8, loc="upper left")
    fig.suptitle("Removal fraction per integral stratum (all kept PbWO4 rows, clean and not)", fontsize=11)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    t0 = time.time()
    mmax, src = s3.get_max_noise(0.0, False)
    print("[cut] <max noise>", mmax, flush=True)
    tab, fr, pops, data, res, boots = [], {}, {}, {}, {}, {}
    calib = {}
    for rt in RTS:
        pops[rt] = population(rt)
        d = sc.load_data(rt)
        assert (CACHE / f"exo_{rt}.npz").exists() and d["cat"].size == d["integral"].size
        S = lc.rt_setup(rt, lc.RT_RUNS[rt][0])
        data[rt] = d
        calib[rt] = []
        for r in lc.RT_RUNS[rt]:
            f = sc.module_factor(r, S["names"])
            calib[rt].append((r, sc._FAC[r][1], sc._FAC[r][2], float(np.median(f[(S["pwo4"]) & (f > 0)]))))
        fractions(rt, d, pops[rt], tab, fr)
        res[rt], E = curves(rt, d, S, mmax[rt][0])
        boots[rt] = paired_boot(d, E)
        print(f"[cut] {rt}: done, {time.time() - t0:.0f} s", flush=True)
    # ---- baseline tables
    bad = 0.0
    dev = {}
    for rt in RTS:
        for mode in sc.MODES:
            for est in ESTS:
                R = res[rt][mode][est]
                ref = R["ref"]
                tab.append(("range", rt, mode, f"median_est{est}", HI[0], HI[1], ref["n"], ref["med"], ref["err"], "high-integral reference, wsumm"))
                for b, o in enumerate(R["bins"]):
                    dv, de = s3.dev_of(o, ref)
                    tab.append(("bins", rt, mode, f"median_est{est}", EDGES[b], EDGES[b + 1], o["n"], o["med"], o["err"], "clean rows, per-stratum median"))
                    tab.append(("bins", rt, mode, f"dev_pct_est{est}", EDGES[b], EDGES[b + 1], o["n"], 100 * dv, 100 * de, ""))
                for rg in RANGES4:
                    o = R["ranges"][rg]
                    dv, de = s3.dev_of(o, ref)
                    dev[(rt, mode, est, rg)] = (dv, de, o["n"])
                    tab.append(("range", rt, mode, f"dev_pct_est{est}", rg[0], rg[1], o["n"], 100 * dv, 100 * de, "wsumm / ref(200-3000) - 1, same selection"))
    # reproduction of S3 (mode none, estimator 0 and ii)
    ref_tsv = {}
    for ln in open(HERE / f"linearity_S3_{STAMP}.tsv").read().splitlines()[1:]:
        t = ln.split("\t")
        if t[0] == "bins" and t[2] in ESTS:
            ref_tsv[(t[1], t[2], float(t[3]))] = (float(t[6]), float(t[7]))
    for rt in RTS:
        for est in ESTS:
            for b, o in enumerate(res[rt]["none"][est]["bins"]):
                k = [kk for kk in ref_tsv if kk[0] == rt and kk[1] == est and abs(kk[2] - EDGES[b]) < 1e-3 * EDGES[b]]
                v = ref_tsv[k[0]]
                if np.isfinite(o["med"]):
                    bad = max(bad, abs(o["med"] / v[0] - 1), abs(o["err"] / v[1] - 1))
    print(f"[cut] max rel diff none-mode bins (median, err) vs {Path('linearity_S3_' + STAMP + '.tsv')}: {bad:.2e}", flush=True)
    # ---- differences and verdicts
    verdict = {}
    for rt in RTS:
        for est in ESTS:
            parts = []
            for mode in MODES_CUT:
                sig = []
                for rg in RANGES4:
                    dn, en, _ = dev[(rt, "none", est, rg)]
                    dm, em, nm = dev[(rt, mode, est, rg)]
                    bs = boots[rt][(mode, est, rg)] - boots[rt][("none", est, rg)]
                    df, ef = 100 * (dm - dn), 100 * float(bs.std())
                    eu = 100 * np.hypot(en, em)
                    tab.append(("range_diff", rt, mode, f"ddev_pct_est{est}", rg[0], rg[1], nm, df, ef, f"dev(mode)-dev(none), paired bootstrap ({NPB}); unpaired quadrature error {eu:.4g}"))
                    dev[(rt, mode, est, rg, "diff")] = (df, ef, eu)
                    if np.isfinite(df) and abs(df) > 2 * max(ef, 1e-9) and abs(df) >= 0.1:
                        sig.append(f"{rg[0]:.0f}-{rg[1]:.0f}: {df:+.2f}+-{ef:.2f}")
                parts.append(f"{mode}: " + ("shifts " + "; ".join(sig) if sig else "no range moves by >= 0.1 pp and > 2 sigma"))
            verdict[(rt, est)] = " | ".join(parts)
            tab.append(("verdict", rt, "all", f"est{est}", np.nan, np.nan, 0, np.nan, np.nan, verdict[(rt, est)]))
    sc.write_tsv(HERE / f"linearity_S3cut_{STAMP}.tsv", tab, HEADER)
    # ---- PDF
    L = ["CUT: S3 baseline (raw peak vs fitted integral) with the two standing selection cuts.  All percentages carry 68 % uncertainties (Wilson for fractions, bootstrap for medians / bends).", "",
         "Cut A 'chi2': template-fit chi2/dof (pile-up fitter, ch_chi2) > 4 AND E < 100 MeV removed (potential cross-talk).  E = integral x factor = A_main I_m x factor (MeV per integral unit),",
         "  factor = 'factor' of the calibration file of the run (pileup_rates.run_config(run)['calib']; I_m = iint_wa of the run type's bank).  Calibration files, beam, median PbWO4 factor (MeV / integral):"]
    for rt in RTS:
        L.append("   " + f"{RT_LABEL[rt]:16s} " + "   ".join(f"run {r}: {c} (beam {b} MeV), median factor {f:.5f}" for r, c, b, f in calib[rt]))
    L += ["Cut B 'exo': exclusive exotic category (exotic_p4_module_rates.flags_of, priority f4 > f5 > f1 > f2 > f3, uniform thresholds D1 = 8, T1 = -5, W2 = 3, LAM = 2) in f1-f4 removed; f5 (saturated single) kept.",
          "  Flag source: cache/exo_<rt>.npz, built by linearity_exo_flags.py for the stratified-sample rows only.  'both' = union of A and B.",
          "Population: kept PbWO4 rows (k >= 1, A_main >= 10 ADC) of the 2 rawsum runs per run type.  chi2 fractions: EXACT counts of all rows of the full rawsum npz files (cache/s3cut_pop_<rt>.npz), and the sample estimate as check.",
          "  exo and union: weighted estimate from the stratified sample (class x integral stratum), weights = lc.row_weights, Wilson error from the Kish n_eff of the denominator rows.",
          "Baseline: S3 pipeline (estimators() with the S1 <max noise> for (iii) not used here; '0' raw peak, 'ii' 3-sample mean), clean rows (k == 1, no overflow, window complete), per-stratum median, ranges population-weighted (wsumm),",
          "  all normalised to the 200-3000 reference of the SAME selection.  Cuts remove rows; the weights of the surviving rows are the unchanged full-sample weights.  Mode 'none' reproduces linearity_S3_20261119.tsv",
          f"  (max relative difference of the per-stratum medians and errors: {bad:.1e}).",
          "Caveats: (1) the sample is capped (6000 rows per class, stratum and file), so low-integral fractions are dominated by the effective sample size of few strata; (2) the exo flags see only sample rows, so exo / union fractions",
          "  have no exact check; (3) the paired difference error assumes the bootstrap of rows within strata (the selection mask moves with the row); the unpaired quadrature error is quoted in the TSV note;",
          "  (4) 'removed % of the kept population' is of ALL kept rows (clean and not), the 'clean' lines are the fractions among k == 1 clean rows (the rows the baseline uses); (5) E < 100 MeV holds for most low-integral rows,",
          "  so the chi2 cut acts mainly at low integral by construction; (6) the S3 high-integral drop above integral 3000 is not part of the test (ranges end at 3000).", "",
          "Table 1: removed fraction, % of kept PbWO4 rows (68 % Wilson interval)"]
    L.append(f"{'run type':16s}{'chi2 exact':>26s}{'chi2 sample':>26s}{'exo (sample)':>26s}{'union (sample)':>26s}{'chi2&exo overlap':>22s}")
    for rt in RTS:
        o, ce = fr[rt], fr[rt]["chi2_exact"]
        L.append(f"{RT_LABEL[rt]:16s}{pe(*ce[:3]):>26s}{pe(*o['chi2_sample']):>26s}{pe(*o['exo_sample']):>26s}{pe(*o['both_sample']):>26s}{pe(o['overlap'][0], o['overlap'][1], o['overlap'][2]):>22s}")
    L.append("   exact chi2 population rows: " + ", ".join(f"{RT_LABEL[rt]} {fr[rt]['chi2_exact'][3]}" for rt in RTS))
    L += ["", "Table 2: removed fraction among CLEAN rows (k == 1, no overflow, window complete), % (68 % Wilson), sample estimates"]
    L.append(f"{'run type':16s}{'chi2':>26s}{'exo':>26s}{'union':>26s}{'chi2 exact (clean)':>26s}")
    for rt in RTS:
        o = fr[rt]
        pc = sc.wilson(float(pops[rt]["rej"][0].sum()), float(pops[rt]["tot"][0].sum()))
        L.append(f"{RT_LABEL[rt]:16s}{pe(*o['chi2_clean']):>26s}{pe(*o['exo_clean']):>26s}{pe(*o['both_clean']):>26s}{pe(100 * pc[0], 100 * pc[1], 100 * pc[2]):>26s}")
    L += ["", "Table 3: removed fraction per E range (all kept rows, sample estimate), % (68 % Wilson)"]
    L.append(f"{'run type / cut':22s}" + "".join(f"{lab + ' MeV':>22s}" for lab in EB_LAB))
    for rt in RTS:
        for mode in MODES_CUT:
            L.append(f"{RT_LABEL[rt] + ' ' + mode:22s}" + "".join(f"{pe(*fr[rt][(mode, j)]):>22s}" if fr[rt][(mode, j)] else f"{'n/a':>22s}" for j in range(EB.size - 1)))
    L.append("  per integral stratum and per E range for the exact chi2 counts, and clean-row versions: TSV table pop_frac; per-stratum chi2 curve and sample curves: page 'removal'.")
    text_page(pdf := PdfPages(HERE / f"linearity_S3cut_{STAMP}.pdf"), "CUT: definitions, calibration, removal fractions", L)
    fig_curves(pdf, "0", res, RTS)
    fig_curves(pdf, "ii", res, RTS)
    fig_removal(pdf, pops, data)
    D = ["Table 4: S3 bend, dev = median(raw/integral in range) / median(ref 200-3000) - 1, % +- error, clean rows, population-weighted ranges.  d(mode) = dev(mode) - dev(none) +- paired-bootstrap error (unpaired in [ ]).", ""]
    for est in ESTS:
        D.append(f"estimator {s3.EST_NAME[est]}")
        D.append(f"{'run type':16s}{'range':>10s}{'none':>16s}{'chi2':>16s}{'d chi2':>22s}{'exo':>16s}{'d exo':>22s}{'both':>16s}{'d both':>22s}")
        for rt in RTS:
            for rg in RANGES4:
                row = f"{RT_LABEL[rt]:16s}{f'{rg[0]:.0f}-{rg[1]:.0f}':>10s}"
                dn, en, _ = dev[(rt, "none", est, rg)]
                row += f"{100 * dn:+8.2f}+-{100 * en:5.2f}  "
                for mode in MODES_CUT:
                    dm, em, _ = dev[(rt, mode, est, rg)]
                    df, ef, eu = dev[(rt, mode, est, rg, "diff")]
                    row += f"{100 * dm:+8.2f}+-{100 * em:5.2f}  {df:+6.2f}+-{ef:4.2f} [{eu:4.2f}]  "
                D.append(row)
        D.append("")
    D.append("Verdicts (does the cut change the bend? 'shifts' = |d| > 2 sigma of the paired error AND >= 0.1 percentage point):")
    for rt in RTS:
        for est in ESTS:
            D.append(f"  {RT_LABEL[rt]:16s} est {est:>2s}: {verdict[(rt, est)]}")
    text_page(pdf, "CUT: bend with and without the cuts, difference and verdict", D, 6.2)
    pdf.close()
    # ---- console summary
    for rt in RTS:
        o = fr[rt]
        print(f"[cut] {rt}: chi2 exact {pe(*o['chi2_exact'][:3])} % (n {o['chi2_exact'][3]}), chi2 sample {pe(*o['chi2_sample'])}, exo {pe(*o['exo_sample'])}, union {pe(*o['both_sample'])}; clean: chi2 {pe(*o['chi2_clean'])} exo {pe(*o['exo_clean'])} union {pe(*o['both_clean'])}")
    for rt in RTS:
        for est in ESTS:
            print(f"[cut] {rt} est {est}: " + "; ".join(f"{rg[0]:.0f}-{rg[1]:.0f}: none {100 * dev[(rt, 'none', est, rg)][0]:+.2f}, both {100 * dev[(rt, 'both', est, rg)][0]:+.2f} (d {dev[(rt, 'both', est, rg, 'diff')][0]:+.2f}+-{dev[(rt, 'both', est, rg, 'diff')][1]:.2f})" for rg in RANGES4))
            print("      verdict:", verdict[(rt, est)])
    print(f"[cut] done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
