#!/usr/bin/env python3
"""linearity_s4_clean_sample.py -- S4 of the raw-peak vs fitted-integral linearity study (2026-11-19): size the secondary-pulse contribution to the bend of raw / integral.

    export PRAD2_DATABASE_DIR=/Users/L00338853/work/PRad/prad2evviewer/database
    python3 waveform_analysis/pileup_analysis/linearity/linearity_s4_clean_sample.py [--procs 4] [--nboot 200] [--stamp 20261119] [--out DIR]

Question: the median raw peak / fitted integral (raw = max over the 100-sample record of Y - ped_pipe, integral = A_main I_m) bends up below integral ~100.  How much of the bend is
caused by secondary pulses (fit k >= 2, or an unfitted pulse in a k = 1 record) as opposed to the single-pulse noise-maximum effect (S1-S3)?  S4 compares populations of the data cache.
Standing selection (linearity_s4s7_common, mode 'both'): chi2/dof > 4 & E < 100 MeV removed, exotic f1-f4 removed.  The same analysis is also run for mode 'none' (table suffix '@none') as a
cross-check; with 'none' and population B the per-bin medians are those of the S3 'bins' estimator 0 (checked at run time against linearity_S3_<stamp>.tsv).
Populations (rows kept by the selection; integral bins = EDGES strata and the ranges 40-57, 57-82, 82-118, 120-250 plus 40-82 and 40-100 ('<100'); reference range HI = 200-3000):
  A  all selected rows (k >= 1).
  B  clean k == 1: d['clean'] = (k == 1, nclip == 0, main fit window not truncated).
  C  clean isolated non-f1: B and exotic category != f1 (a no-op in mode 'both', which already removes f1-f4) and
       (iso)  the residual of Y - [A_main shape(bank, 4 i - tmain) + (ped_fit - ped_pipe)] (Y = wf - ped_pipe; single-pulse model of the fit, including the fit's own baseline offset, which the
              brief's wording leaves open; without it a baseline offset of the fit would produce runs) has NO run of >= 2 consecutive samples with residual > 3 sigma_ref (the module's sig_ref)
              among the samples outside |i - i*| <= 2, i* = rint((tmain + t_pk) / 4 ns) (as in S3); and
       (arg)  |raw argmax - i*| <= 1 (S3 criterion).
  D  rows with k >= 2 (the contrast).
Figure of merit: POPULATION-WEIGHTED median (weights lc.row_weights) of r = raw / integral per bin, normalised to the median of the SAME population and selection over HI (200-3000).
bend(range) = median_r(range) / median_r(HI) - 1.  Secondary-pulse contribution = bend(A) - bend(C), fraction = (bend(A) - bend(C)) / bend(A).  The reference is the population's own HI median
(for A the HI median itself contains the high-integral secondary pulses; the difference is part of the quantity, stated in the text page).
Statistics: ranges: joint bootstrap (nboot replicates; rows resampled with replacement within their (class, integral stratum) cells, weights stay with the rows) of all populations at once, so
the error of bend(A) - bend(C) and of the fraction accounts for the A/C overlap and the shared reference; bend, contribution and fraction errors are the replicate standard deviations.  Curve
bins: lc/S3 wsumm (strata bootstrap, 100 replicates) with the reference error from the joint bootstrap.  Fractions (pass fractions, argmax-away): weighted fractions with 68 % Wilson errors from
the Kish effective sample size of the base rows (s4s7_common.wfrac).  A bin needs >= 20 rows.  'Mean over run types' = plain average of the four run types, errors in quadrature / 4.
Argmax-away: |raw argmax - i*| > 2 samples (the raw maximum is not on the main pulse).  Effect on the raw peak: weighted median r of away rows vs the rest (population A), per range.
Outputs (this folder): linearity_S4_<stamp>.pdf (text, ratio curves 2x2, bend table, argmax-away, examples) and linearity_S4_<stamp>.tsv with columns
  table, run_type, population, quantity, lo, hi, n, value, err, note
  table: curve | ref | bend | contrib | pass | away | away_eff | check (a suffix '@none' = selection mode 'none'); lo, hi = integral bin / range; n = rows (cache); value/err in the unit of the
  quantity: ratio_norm (median r / reference), median_raw (un-normalised median r), ref_median, bend_pct, contrib_pct (bend A - bend C, %), contrib_frac_pct, pass_<crit> (%), frac_C_of_A_pct,
  away_pct, ratio_away / ratio_rest (normalised to the A reference), away_over_rest (ratio of the two medians), max_abs_diff (check).
Cache: reads linearity/cache/{data,exo}_<rt>.npz and the run's rawsum npz (bank); writes no new cache.  Run types: 4 (lc.RTS); run 24937 excluded in the caches.
"""
from __future__ import annotations

import sys
import time
import argparse
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import linearity_s4s7_common as sc                      # noqa: E402  (imports linearity_common as lc)
import linearity_common as lc                           # noqa: E402
import numpy as np                                      # noqa: E402
import matplotlib                                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                         # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages    # noqa: E402
import linearity_s3_estimators as s3                    # noqa: E402

plt.rcdefaults()
RTS, RT_LABEL, EDGES = lc.RTS, lc.RT_LABEL, lc.EDGES
HI = s3.HI
RANGES = [(40.0, 57.0), (57.0, 82.0), (82.0, 118.0), (120.0, 250.0), (40.0, 82.0), (40.0, 100.0)]
RNG_ALL = RANGES + [HI]
RNAME = {(40.0, 57.0): "40-57", (57.0, 82.0): "57-82", (82.0, 118.0): "82-118", (120.0, 250.0): "120-250", (40.0, 82.0): "40-82", (40.0, 100.0): "<100 (40-100)", HI: "200-3000 (ref)"}
POPS = ["A", "B", "C", "D"]
POP_NAME = {"A": "A all selected (k>=1)", "B": "B clean k=1", "C": "C clean isolated non-f1", "D": "D k>=2"}
POP_COL = {"A": "k", "B": "tab:blue", "C": "tab:green", "D": "tab:red"}
MODES = ["both", "none"]
MIN_N = s3.MIN_N
SEED = 20261119
N_EX = 3                                                # examples per run type and page
DT, NS = lc.DT, lc.NS


# ------------------------------------------------------------------------------------------------------------ per-row quantities
def row_flags(d, S):
    """(ist, iso_pass, arg_pass, away) for all rows of d; iso_pass only evaluated for clean rows (False elsewhere)."""
    bank = S["bank"]
    row = bank.row[d["midx"].astype(np.int64)]
    tp = bank.t_pk[row].astype(np.float64)
    tm = d["tmain"].astype(np.float64)
    ist = np.rint((tm + tp) / DT).astype(np.int64)
    n = d["integral"].size
    iso = np.zeros(n, bool)
    idx = np.nonzero(d["clean"])[0]
    ii = np.arange(NS)[None, :]
    for s in range(0, idx.size, 40000):
        j = idx[s:s + 40000]
        Y = d["wf"][j].astype(np.float32) - d["ped_pipe"][j][:, None]
        mod = d["amain"][j][:, None] * bank.shape(row[j][:, None], DT * ii - tm[j][:, None], np.float64) + (d["ped_fit"][j] - d["ped_pipe"][j])[:, None].astype(np.float64)
        res = Y - mod
        up = res > 3.0 * d["sig_ref"][j][:, None]
        up &= np.abs(ii - ist[j][:, None]) > 2
        iso[j] = ~(up[:, :-1] & up[:, 1:]).any(axis=1)
    rawarg = d["rawarg"].astype(np.int64)
    return ist, iso, np.abs(rawarg - ist) <= 1, np.abs(rawarg - ist) > 2


def populations(d, mode, iso, arg):
    keep = d["keep"][mode]
    A = keep & (d["k"] >= 1)
    B = A & d["clean"]
    C = B & (d["cat"] != 1) & iso & arg
    D = keep & (d["k"] >= 2)
    return dict(A=A, B=B, C=C, D=D)


# ------------------------------------------------------------------------------------------------------------ joint bootstrap of range medians
def _wmed(xs, ws):
    cw = np.cumsum(ws)
    return float(np.interp(0.5 * cw[-1], cw - 0.5 * ws, xs)) if xs.size >= 1 else np.nan


def range_meds(r, w, x, flags):
    """[npop, nrange(+HI)] weighted medians of r over (pop flags) x (range of x); nan if < MIN_N rows."""
    o = np.argsort(r, kind="stable")
    r, w, x = r[o], w[o], x[o]
    fl = {p: f[o] for p, f in flags.items()}
    out = np.full((len(POPS), len(RNG_ALL)), np.nan)
    rm = [(x >= lo) & (x < hi) for lo, hi in RNG_ALL]
    for i, p in enumerate(POPS):
        for j, m in enumerate(rm):
            mm = fl[p] & m
            if mm.sum() >= MIN_N:
                out[i, j] = _wmed(r[mm], w[mm])
    return out


def joint_boot(r, w, x, cell, flags, nboot, seed):
    """(point [npop, nrange], replicate stack [nboot, npop, nrange]) of range_meds; resampling within cells."""
    pt = range_meds(r, w, x, flags)
    srt = np.argsort(cell, kind="stable")
    r, w, x, cell = r[srt], w[srt], x[srt], cell[srt]
    flags = {p: f[srt] for p, f in flags.items()}
    u, first, cnt = np.unique(cell, return_index=True, return_counts=True)
    start, count = np.repeat(first, cnt), np.repeat(cnt, cnt)
    rng = np.random.default_rng(seed)
    reps = np.empty((nboot,) + pt.shape)
    for b in range(nboot):
        ix = start + np.minimum((rng.random(r.size) * count).astype(np.int64), count - 1)
        reps[b] = range_meds(r[ix], w[ix], x[ix], {p: f[ix] for p, f in flags.items()})
    return pt, reps


def stat(v, reps):
    return float(np.nanstd(reps)) if np.isfinite(v) else np.nan


# ------------------------------------------------------------------------------------------------------------ worker (one run type)
def work(args):
    rt, nboot = args
    t0 = time.time()
    d = sc.load_data(rt)
    S = lc.rt_setup(rt, lc.RT_RUNS[rt][0])
    ist, iso, arg, away = row_flags(d, S)
    x, w, st = d["integral"], d["w"], d["stratum"]
    r = d["raw"].astype(np.float64) / x
    cellid = (~d["clean"]).astype(np.int64) * 1000 + st.astype(np.int64)
    out = dict(rt=rt, n=int(x.size), iso_all=float(iso[d["clean"]].mean()))
    out["modes"] = {}
    for mode in MODES:
        P = populations(d, mode, iso, arg)
        M = dict(n={p: int(P[p].sum()) for p in POPS})
        # range medians, joint bootstrap (rows with x in the union of the ranges)
        use = (x >= 40.0) & (x < 3000.0) & P["A"]
        use |= (x >= 40.0) & (x < 3000.0) & P["D"]
        pt, reps = joint_boot(r[use], w[use], x[use], cellid[use], {p: P[p][use] for p in POPS}, nboot, SEED)
        ref = pt[:, -1]
        M["med"] = pt
        M["med_err"] = np.array([[stat(pt[i, j], reps[:, i, j]) for j in range(pt.shape[1])] for i in range(len(POPS))])
        with np.errstate(all="ignore"):
            bend = pt / ref[:, None] - 1.0
            brep = reps / reps[:, :, -1:] - 1.0
            M["bend"] = bend
            M["bend_err"] = np.array([[stat(bend[i, j], brep[:, i, j]) for j in range(pt.shape[1])] for i in range(len(POPS))])
            cA, cC = POPS.index("A"), POPS.index("C")
            con = bend[cA] - bend[cC]
            crep = brep[:, cA] - brep[:, cC]
            frc = 100.0 * con / bend[cA]
            frep = 100.0 * crep / brep[:, cA]
            cB = POPS.index("B")
            conB, cBrep = bend[cA] - bend[cB], brep[:, cA] - brep[:, cB]
            frB, frBrep = 100.0 * conB / bend[cA], 100.0 * cBrep / brep[:, cA]
        M["conB"], M["conB_err"] = 100 * conB, np.array([100 * stat(conB[j], cBrep[:, j]) for j in range(conB.size)])
        M["fracB"], M["fracB_err"] = frB, np.array([stat(frB[j], frBrep[:, j]) for j in range(frB.size)])
        M["con"], M["con_err"] = 100 * con, np.array([100 * stat(con[j], crep[:, j]) for j in range(con.size)])
        M["frac"], M["frac_err"] = frc, np.array([stat(frc[j], frep[:, j]) for j in range(frc.size)])
        M["n_rng"] = {p: [int((P[p] & (x >= lo) & (x < hi)).sum()) for lo, hi in RNG_ALL] for p in POPS}
        # curves per EDGES bin
        cur = {p: [] for p in POPS}
        for b in range(EDGES.size - 1):
            lo, hi = EDGES[b], EDGES[b + 1]
            mb = (x >= lo) & (x < hi) if b < EDGES.size - 2 else (x >= lo) & (x <= hi)
            for p in POPS:
                m = P[p] & mb
                cur[p].append(s3.wsumm(r[m], w[m], st[m]))
        M["curve"] = cur
        # pass fractions over B, away fractions over A, B, D (EDGES bins and ranges)
        pf, af, ae = {}, {}, {}
        crit = {"isolation": iso, "argmax_pm1": arg, "non_f1": d["cat"] != 1, "all_C": iso & arg & (d["cat"] != 1)}
        bins = [(EDGES[b], EDGES[b + 1], (x >= EDGES[b]) & (x < EDGES[b + 1]) if b < EDGES.size - 2 else (x >= EDGES[b]) & (x <= EDGES[b + 1])) for b in range(EDGES.size - 1)]
        rngs = [(lo, hi, (x >= lo) & (x < hi)) for lo, hi in RNG_ALL]
        for lo, hi, mb in bins + rngs:
            for c, f in crit.items():
                pf[(c, lo, hi)] = sc.wfrac(f, w, P["B"] & mb)
            pf[("C_of_A", lo, hi)] = sc.wfrac(P["C"], w, P["A"] & mb)
            for p in ("A", "B", "D"):
                af[(p, lo, hi)] = sc.wfrac(away, w, P[p] & mb)
        for lo, hi, mb in rngs + bins:
            ma = P["A"] & mb
            ra, rr = ma & away, ma & ~away
            oa, orr = s3.wsumm(r[ra], w[ra], st[ra]), s3.wsumm(r[rr], w[rr], st[rr])
            ae[(lo, hi)] = (oa, orr)
        M["pass"], M["away"], M["away_eff"] = pf, af, ae
        out["modes"][mode] = M
    # check against S3 (mode none, population B): raw medians per bin
    out["check_B_none"] = np.array([o["med"] for o in out["modes"]["none"]["curve"]["B"]])
    # examples: 3 low-integral rows of C and 3 argmax-away rows of A (mode both), random
    rng = np.random.default_rng(SEED + RTS.index(rt))
    P = populations(d, "both", iso, arg)
    ex = {}
    for name, cand in (("C", np.nonzero(P["C"] & (x >= 40) & (x < 100))[0]), ("away", np.nonzero(P["A"] & away & (x >= 40) & (x < 150))[0])):
        sel = np.sort(rng.choice(cand, N_EX, replace=False))
        L = []
        tg = np.arange(0.0, 400.0, 0.5)
        for i in sel:
            row = int(S["bank"].row[int(d["midx"][i])])
            off = float(d["ped_fit"][i] - d["ped_pipe"][i])
            main = d["amain"][i] * S["bank"].shape(np.full(tg.size, row), tg - float(d["tmain"][i]), np.float64)
            allp = np.full(tg.size, 0.0)
            for jj in range(int(d["k"][i])):
                allp += d["a"][i, jj] * S["bank"].shape(np.full(tg.size, row), tg - float(d["t"][i, jj]), np.float64)
            L.append(dict(Y=d["wf"][i].astype(np.float64) - d["ped_pipe"][i], tg=tg, main=main + off, allp=allp + off, ist=int(ist[i]), rawarg=int(d["rawarg"][i]), run=int(d["run"][i]),
                          evn=int(d["evn"][i]), name=str(S["names"][int(d["midx"][i])]), x=float(x[i]), k=int(d["k"][i]), tmain=float(d["tmain"][i]), sig=float(d["sig_ref"][i]),
                          raw_ratio=float(r[i]), iso=bool(iso[i]), arg=bool(arg[i])))
        ex[name] = L
    out["examples"] = ex
    out["time"] = time.time() - t0
    print(f"[s4] {rt}: {out['time']:.0f} s, isolation pass {100 * out['iso_all']:.1f} % of clean", flush=True)
    return out


# ------------------------------------------------------------------------------------------------------------ table
def build_tab(res, s3tsv):
    tab = []
    sx = lambda m: "" if m == "both" else "@none"
    for rt in RTS:
        for mode in MODES:
            M = res[rt]["modes"][mode]
            sfx = sx(mode)
            note0 = f"selection {mode}"
            for j, (lo, hi) in enumerate(RNG_ALL):
                for i, p in enumerate(POPS):
                    tab.append(("ref" + sfx if (lo, hi) == HI else "bend" + sfx, rt, p, "ref_median" if (lo, hi) == HI else "median_raw", lo, hi, M["n_rng"][p][j], M["med"][i, j], M["med_err"][i, j], note0))
                    if (lo, hi) != HI:
                        tab.append(("bend" + sfx, rt, p, "bend_pct", lo, hi, M["n_rng"][p][j], 100 * M["bend"][i, j], 100 * M["bend_err"][i, j], note0 + "; median(range)/median(200-3000) - 1, same population"))
                if (lo, hi) != HI:
                    tab.append(("contrib" + sfx, rt, "A-C", "contrib_pct", lo, hi, M["n_rng"][("A")][j], M["con"][j], M["con_err"][j], note0 + "; bend(A) - bend(C), joint bootstrap"))
                    tab.append(("contrib" + sfx, rt, "A-C", "contrib_frac_pct", lo, hi, M["n_rng"]["A"][j], M["frac"][j], M["frac_err"][j], note0 + "; 100 (bend A - bend C) / bend A"))
                    tab.append(("contrib" + sfx, rt, "A-B", "contrib_pct", lo, hi, M["n_rng"]["A"][j], M["conB"][j], M["conB_err"][j], note0 + "; bend(A) - bend(B): no waveform-based selection in B"))
                    tab.append(("contrib" + sfx, rt, "A-B", "contrib_frac_pct", lo, hi, M["n_rng"]["A"][j], M["fracB"][j], M["fracB_err"][j], note0 + "; 100 (bend A - bend B) / bend A"))
            ref = {p: dict(med=M["med"][i, -1], err=M["med_err"][i, -1]) for i, p in enumerate(POPS)}
            for p in POPS:
                for b, o in enumerate(M["curve"][p]):
                    dv, de = s3.dev_of(o, ref[p])
                    lo, hi = EDGES[b], EDGES[b + 1]
                    tab.append(("curve" + sfx, rt, p, "ratio_norm", lo, hi, o["n"], o["med"] / ref[p]["med"] if np.isfinite(o["med"]) else np.nan, de, note0))
                    tab.append(("curve" + sfx, rt, p, "median_raw", lo, hi, o["n"], o["med"], o["err"], note0))
            for (c, lo, hi), v in M["pass"].items():
                nm = "frac_C_of_A_pct" if c == "C_of_A" else f"pass_{c}_pct"
                tab.append(("pass" + sfx, rt, "A" if c == "C_of_A" else "B", nm, lo, hi, v[3], v[0], 0.5 * (v[1] + v[2]), note0 + f"; Wilson 68 % -{v[1]:.3g} +{v[2]:.3g}, n_eff {v[4]:.0f}"))
            for (p, lo, hi), v in M["away"].items():
                tab.append(("away" + sfx, rt, p, "away_pct", lo, hi, v[3], v[0], 0.5 * (v[1] + v[2]), note0 + f"; |argmax - i*| > 2; Wilson 68 % -{v[1]:.3g} +{v[2]:.3g}, n_eff {v[4]:.0f}"))
            for (lo, hi), (oa, orr) in M["away_eff"].items():
                ra = ref["A"]["med"]
                tab.append(("away_eff" + sfx, rt, "A_away", "ratio_away", lo, hi, oa["n"], oa["med"] / ra, oa["err"] / ra, note0 + "; median raw/integral of rows with argmax away, / A reference"))
                tab.append(("away_eff" + sfx, rt, "A_rest", "ratio_rest", lo, hi, orr["n"], orr["med"] / ra, orr["err"] / ra, note0 + "; rows with |argmax - i*| <= 2, / A reference"))
                if np.isfinite(oa["med"]) and np.isfinite(orr["med"]):
                    q = oa["med"] / orr["med"]
                    tab.append(("away_eff" + sfx, rt, "A", "away_over_rest", lo, hi, oa["n"] + orr["n"], q, q * np.hypot(oa["err"] / oa["med"], orr["err"] / orr["med"]), note0))
        # S3 check
        cb = res[rt]["check_B_none"]
        e0 = np.array(s3tsv[rt])
        ok = np.isfinite(cb) & np.isfinite(e0)
        tab.append(("check", rt, "B@none", "max_abs_diff", EDGES[0], EDGES[-1], int(ok.sum()), float(np.max(np.abs(cb[ok] - e0[ok]) / e0[ok])) if ok.any() else np.nan, np.nan,
                    "max relative difference of the per-bin raw medians (S4 weighted, selection none, population B) to the S3 bins estimator 0"))
    for j, (lo, hi) in enumerate(RNG_ALL[:-1]):
        for mode in MODES:
            f = np.array([res[rt]["modes"][mode]["frac"][j] for rt in RTS])
            e = np.array([res[rt]["modes"][mode]["frac_err"][j] for rt in RTS])
            c = np.array([res[rt]["modes"][mode]["con"][j] for rt in RTS])
            ce = np.array([res[rt]["modes"][mode]["con_err"][j] for rt in RTS])
            tab.append(("contrib" + ("" if mode == "both" else "@none"), "mean_over_run_types", "A-C", "contrib_frac_pct", lo, hi, 4, float(np.nanmean(f)), float(np.sqrt(np.nansum(e ** 2)) / 4), "unweighted mean of the 4 run types"))
            tab.append(("contrib" + ("" if mode == "both" else "@none"), "mean_over_run_types", "A-C", "contrib_pct", lo, hi, 4, float(np.nanmean(c)), float(np.sqrt(np.nansum(ce ** 2)) / 4), "unweighted mean of the 4 run types"))
    return tab


def read_s3(path):
    out = {rt: [np.nan] * (EDGES.size - 1) for rt in RTS}
    for ln in open(path).read().splitlines()[1:]:
        f = ln.split("\t")
        if f[0] == "bins" and f[2] == "0":
            b = int(np.argmin(np.abs(EDGES[:-1] - float(f[3]))))
            out[f[1]][b] = float(f[6])
    return out


# ------------------------------------------------------------------------------------------------------------ pages
def fm(v, e, p=1, pct=True):
    if not np.isfinite(v):
        return "     n/a      "
    return f"{v:7.{p}f} +-{e:4.{p}f}"


def text_pages(res, tab):
    L1 = ["S4 clean sample: size of the secondary-pulse contribution to the bend of median raw peak / fitted integral (2026-11-19)", "",
          "Raw peak = max(Y - ped_pipe) over the 100-sample record; integral = A_main I_m; r = raw / integral; PbWO4 only, run 24937 excluded; 4 run types (0.73, 2.24, 3.49 GeV H2, 2.24 GeV Ta X17).",
          "Selection (standing, mode 'both'): chi2/dof > 4 & E < 100 MeV removed; exotic f1-f4 removed.  A '@none' copy (S1-S3 selection) is in the TSV and in the last text page.", "",
          "Populations (same integral bins; EDGES = 28 strata 40-3e4, ranges 40-57, 57-82, 82-118, 120-250, 40-82, 40-100):",
          "  A  all selected rows (k >= 1).        B  clean k == 1 (nclip == 0, main window not truncated).        D  rows with k >= 2 (contrast).",
          "  C  clean isolated non-f1 = B and exotic category != f1 (no-op in mode 'both') and",
          "       isolation: residual Y - [A_main shape(bank, 4 i - tmain) + (ped_fit - ped_pipe)] has no run of >= 2 consecutive samples > 3 sigma_ref outside |i - i*| <= 2 (i* = rint((tmain + t_pk)/4 ns)),",
          "       and |raw argmax - i*| <= 1 (S3 criterion).",
          "Figure of merit: population-weighted median of r (weights lc.row_weights) per bin, normalised to the median of the same population and selection in 200-3000.",
          "  bend(range) = median(range) / median(200-3000) - 1;   secondary-pulse contribution = bend(A) - bend(C);  fraction = (bend(A) - bend(C)) / bend(A).",
          "Errors: joint bootstrap (rows resampled within their class x stratum cells, all populations in the same replicate) for medians, bends, contribution and fraction;",
          "  Wilson 68 % with the Kish n_eff for all percentages of rows (pass fractions, argmax-away).  No unweighted mean is used for a result except 'mean over run types' (plain mean of 4).", "",
          "Caveats:",
          "  * Each population is normalised to ITS OWN high-integral median: the A reference contains the secondary pulses present at high integral, so bend(A) - bend(C) is the secondary-pulse excess of the",
          "    bend relative to the clean sample's, not the absolute pile-up bias of the raw peak.  Rows with k >= 2 are by construction not isolated; the fitter's k is itself selection-biased at low A.",
          "  * C is a SELECTION on a noise-sensitive quantity: requiring |argmax - i*| <= 1 removes rows whose noise maximum falls elsewhere and the isolation test removes upward noise fluctuations (> 3 sigma_ref",
          "    runs), both of which bias r low at low integral relative to B; the bend(C) at 40-57 is therefore a lower bound of the single-pulse bend and bend(A) - bend(C) an UPPER bound of the secondary",
          "    contribution (compare B: bend(A) - bend(B), which has no waveform-based selection).",
          "  * sigma_ref of most modules is the median of the others (few reference waveforms); the 3 sigma residual test is blind to secondary pulses below ~2-3 sigma_ref (~ a few ADC).",
          "  * The data sample is stratified; the weights are population estimates; bins need >= 20 rows.  A raw-peak ratio of rows with a main-pulse at the very record edge (i* near 0 or 99) is not special-cased."]
    L2 = ["Bend (%) of median raw / integral over the 200-3000 reference, selection 'both'   (value +- bootstrap error; n = cache rows of A / C in the range)", ""]
    hdr = f"{'run type':18s}{'range':16s}" + "".join(f"{p + ' bend %':>16s}" for p in POPS) + "      A - C (pts)       (A-C)/A (%)       (A-B)/A (%)    nA / nC"
    L2.append(hdr)
    for rt in RTS:
        M = res[rt]["modes"]["both"]
        for j, rg in enumerate(RNG_ALL[:-1]):
            L2.append(f"{RT_LABEL[rt]:18s}{RNAME[rg]:16s}" + "".join(f"{fm(100 * M['bend'][i, j], 100 * M['bend_err'][i, j]):>16s}" for i in range(4)) +
                      f"   {fm(M['con'][j], M['con_err'][j]):>16s}  {fm(M['frac'][j], M['frac_err'][j]):>16s}  {fm(M['fracB'][j], M['fracB_err'][j]):>16s}   {M['n_rng']['A'][j]}/{M['n_rng']['C'][j]}")
        L2.append(f"{'':18s}{'ref med (raw/int)':16s}" + "".join(f"{M['med'][i, -1]:>16.4f}" for i in range(4)))
        L2.append("")
    L2.append("Mean over the four run types (plain mean, errors in quadrature / 4):")
    for j, rg in enumerate(RNG_ALL[:-1]):
        f = [t for t in tab if t[0] == "contrib" and t[1] == "mean_over_run_types" and t[3] == "contrib_frac_pct" and t[4] == rg[0] and t[5] == rg[1]][0]
        c = [t for t in tab if t[0] == "contrib" and t[1] == "mean_over_run_types" and t[3] == "contrib_pct" and t[4] == rg[0] and t[5] == rg[1]][0]
        L2.append(f"   {RNAME[rg]:16s} A - C = {c[7]:6.2f} +- {c[8]:4.2f} pts    fraction of bend(A) = {f[7]:6.1f} +- {f[8]:4.1f} %")
    L2 += ["", "Cross-check with selection 'none' (S1-S3 selection), fraction (A-C)/A (%):"]
    for rt in RTS:
        M = res[rt]["modes"]["none"]
        L2.append(f"   {RT_LABEL[rt]:18s}" + "  ".join(f"{RNAME[rg].split(' ')[0]}: {fm(M['frac'][j], M['frac_err'][j])}" for j, rg in enumerate(RNG_ALL[:-1])))
    L3 = ["Pass fractions (weighted, Wilson 68 %) of the criteria of C among B (clean k = 1), selection 'both'; and C as a fraction of A", ""]
    cr = ["isolation", "argmax_pm1", "non_f1", "all_C"]
    L3.append(f"{'run type':18s}{'range':16s}" + "".join(f"{c:>20s}" for c in cr) + f"{'C / A':>20s}")
    for rt in RTS:
        M = res[rt]["modes"]["both"]
        for rg in RANGES[:4] + [RNG_ALL[-1]]:
            vv = [M["pass"][(c, *rg)] for c in cr] + [M["pass"][("C_of_A", *rg)]]
            L3.append(f"{RT_LABEL[rt]:18s}{RNAME[rg]:16s}" + "".join(f"{v[0]:12.1f} +{0.5 * (v[1] + v[2]):4.1f}   " if np.isfinite(v[0]) else f"{'n/a':>20s}" for v in vv))
        L3.append("")
    L3 += ["Argmax away from the main pulse (|raw argmax - i*| > 2), % of rows with Wilson error, and median raw/integral (normalised to the A reference) of away vs the other rows of A:", ""]
    L3.append(f"{'run type':18s}{'range':16s}{'A away %':>16s}{'B away %':>16s}{'D away %':>16s}{'r away':>16s}{'r rest':>16s}{'away/rest':>16s}")
    for rt in RTS:
        M = res[rt]["modes"]["both"]
        ra = M["med"][0, -1]
        for rg in RANGES[:4] + [RNG_ALL[-1]]:
            oa, orr = M["away_eff"][rg]
            q = oa["med"] / orr["med"] if np.isfinite(oa["med"]) and np.isfinite(orr["med"]) else np.nan
            qe = q * np.hypot(oa["err"] / oa["med"], orr["err"] / orr["med"]) if np.isfinite(q) else np.nan
            a = lambda p: M["away"][(p, *rg)]
            L3.append(f"{RT_LABEL[rt]:18s}{RNAME[rg]:16s}" + "".join(f"{a(p)[0]:9.2f} +{0.5 * (a(p)[1] + a(p)[2]):4.2f}  " for p in ("A", "B", "D")) +
                      f"{oa['med'] / ra:9.3f} +{oa['err'] / ra:5.3f}  {orr['med'] / ra:9.3f} +{orr['err'] / ra:5.3f}  {q:9.3f} +{qe:5.3f}")
        L3.append("")
    return [L1, L2, L3]


def curve_page(pdf, res, mode="both"):
    fig, axs = plt.subplots(2, 2, figsize=(15, 10), constrained_layout=True, sharex=True, sharey=True)
    xs = np.sqrt(EDGES[:-1] * EDGES[1:])
    rtc = dict(zip(RTS, ["tab:blue", "tab:orange", "tab:green", "tab:red"]))
    for ax, p in zip(axs.ravel(), POPS):
        for rt in RTS:
            M = res[rt]["modes"][mode]
            for q, ls, al in (("A", ":", 0.5), (p, "-", 1.0)):
                if q == "A" and p != "A":
                    pass
                elif q == "A" and ls == ":":
                    continue
                i = POPS.index(q)
                ref = dict(med=M["med"][i, -1], err=M["med_err"][i, -1])
                med = np.array([o["med"] for o in M["curve"][q]])
                err = np.array([s3.dev_of(o, ref)[1] for o in M["curve"][q]])
                ax.errorbar(xs, med / ref["med"], err, color=rtc[rt], ls=ls, marker="o" if q == p else None, ms=3, lw=1.1 if q == p else 0.8, alpha=al, capsize=1.5, elinewidth=0.8,
                            label=RT_LABEL[rt] if q == p else None)
        ax.axhline(1, color="gray", lw=0.6)
        ax.axvspan(*HI, color="tab:red", alpha=0.07, lw=0)
        ax.set_xscale("log"), ax.set_xlim(40, 3e3), ax.set_ylim(0.8, 1.9), ax.grid(alpha=0.25)
        ax.set_title(POP_NAME[p], fontsize=11)
        ax.set_xlabel("fitted integral A I_m"), ax.set_ylabel("weighted median raw/integral / own 200-3000 median")
    axs[0, 0].legend(fontsize=8, loc="upper right")
    fig.suptitle(f"S4: normalised median raw/integral vs integral, selection '{mode}'; dotted = population A for comparison (panels B, C, D); error bars = bootstrap; bins >= 20 rows", fontsize=11)
    pdf.savefig(fig, dpi=120)
    plt.close(fig)


def away_page(pdf, res):
    fig, axs = plt.subplots(2, 2, figsize=(15, 10), constrained_layout=True)
    xs = np.sqrt(EDGES[:-1] * EDGES[1:])
    rtc = dict(zip(RTS, ["tab:blue", "tab:orange", "tab:green", "tab:red"]))
    for rt in RTS:
        M = res[rt]["modes"]["both"]
        for p, ls in (("A", "-"), ("D", "--")):
            v = np.array([M["away"][(p, EDGES[b], EDGES[b + 1])] for b in range(EDGES.size - 1)])
            ok = np.isfinite(v[:, 0]) & (v[:, 3] >= MIN_N)
            axs[0, 0].errorbar(xs[ok], v[ok, 0], [v[ok, 1], v[ok, 2]], color=rtc[rt], ls=ls, marker="o", ms=3, lw=1, capsize=1.5, label=f"{RT_LABEL[rt]} {p}")
        v = np.array([M["pass"][("all_C", EDGES[b], EDGES[b + 1])] for b in range(EDGES.size - 1)])
        ok = np.isfinite(v[:, 0]) & (v[:, 3] >= MIN_N)
        axs[0, 1].errorbar(xs[ok], v[ok, 0], [v[ok, 1], v[ok, 2]], color=rtc[rt], marker="o", ms=3, lw=1, capsize=1.5, label=RT_LABEL[rt])
        ra = M["med"][0, -1]
        for key, ls, nm in ((0, "--", "away"), (1, "-", "rest")):
            o = [M["away_eff"][(EDGES[b], EDGES[b + 1])][key] for b in range(EDGES.size - 1)]
            med = np.array([q["med"] for q in o]) / ra
            err = np.array([q["err"] for q in o]) / ra
            axs[1, 0].errorbar(xs, med, err, color=rtc[rt], ls=ls, marker="o", ms=3, lw=1, capsize=1.5, label=f"{RT_LABEL[rt]} {nm}")
        for j, rg in enumerate(RANGES[:4]):
            oa, orr = M["away_eff"][rg]
            q = oa["med"] / orr["med"]
            qe = q * np.hypot(oa["err"] / oa["med"], orr["err"] / orr["med"]) if np.isfinite(q) else np.nan
            axs[1, 1].errorbar(j + 0.12 * RTS.index(rt) - 0.18, q, qe, color=rtc[rt], marker="o", capsize=2, label=RT_LABEL[rt] if j == 0 else None)
    axs[0, 0].set_title("fraction of rows with |raw argmax - i*| > 2  (A solid, D dashed)")
    axs[0, 0].set_ylabel("%  (Wilson 68 %)"), axs[0, 0].set_yscale("log")
    axs[0, 1].set_title("C as a fraction of B (all criteria of C passed)"), axs[0, 1].set_ylabel("%")
    axs[1, 0].set_title("A: median raw/integral (/ A ref) of argmax-away rows (dashed) and the rest (solid)"), axs[1, 0].set_ylabel("normalised median")
    axs[1, 1].set_title("A: median raw/integral, away / rest, per range"), axs[1, 1].set_ylabel("ratio")
    axs[1, 1].set_xticks(range(4)), axs[1, 1].set_xticklabels([RNAME[r] for r in RANGES[:4]])
    axs[1, 1].axhline(1, color="gray", lw=0.6)
    for ax in axs.ravel()[:3]:
        ax.set_xscale("log"), ax.set_xlim(40, 3e3), ax.set_xlabel("fitted integral A I_m")
    for ax in axs.ravel():
        ax.grid(alpha=0.25), ax.legend(fontsize=7)
    fig.suptitle("S4: raw argmax away from the main pulse (selection 'both')", fontsize=12)
    pdf.savefig(fig, dpi=120)
    plt.close(fig)


def example_page(pdf, res, name, title):
    fig, axs = plt.subplots(4, 3, figsize=(15, 14), constrained_layout=True)
    n = 0
    for rt in RTS:
        for e in res[rt]["examples"][name]:
            ax = axs.ravel()[n]
            n += 1
            t = DT * np.arange(NS)
            ax.vlines(t, 0, e["Y"], color="0.6", lw=0.8)
            ax.step(t, e["Y"], where="mid", color="0.2", lw=0.8)
            ax.plot(e["tg"], e["allp"], color="tab:red", lw=1.0, label=f"fit, all {e['k']} pulse(s)")
            ax.plot(e["tg"], e["main"], color="tab:blue", lw=1.2, label="main pulse + baseline")
            ax.plot(t[e["rawarg"]], e["Y"][e["rawarg"]], "rv", ms=7, label="raw max")
            ist = int(np.clip(e["ist"], 0, NS - 1))
            ax.plot(t[ist], e["Y"][ist], "s", mfc="none", mec="tab:green", ms=9, mew=1.5, label="i*")
            ax.axhline(3 * e["sig"], color="tab:purple", lw=0.6, ls=":")
            ax.axhline(0, color="gray", lw=0.5)
            ax.set_xlim(max(0, e["tmain"] - 40), min(396, e["tmain"] + 200))
            ax.set_title(f"{RT_LABEL[rt]} run {e['run']} {e['name']} ev {e['evn']}  integral {e['x']:.1f}  k {e['k']}\nr {e['raw_ratio']:.3f}  iso {e['iso']}  |argmax-i*|<=1 {e['arg']}", fontsize=7.5, loc="left")
            ax.tick_params(labelsize=8)
    axs[0, 0].legend(fontsize=6.5)
    fig.suptitle(title + "\npurple dotted = 3 sigma_ref; fit curves include the fit's baseline offset (ped_fit - ped_pipe)", fontsize=10)
    pdf.savefig(fig, dpi=110)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--nboot", type=int, default=200)
    ap.add_argument("--stamp", default="20261119")
    ap.add_argument("--out", default=str(HERE))
    a = ap.parse_args()
    t0 = time.time()
    out = Path(a.out)
    with mp.get_context("fork").Pool(min(a.procs, 4)) as pool:
        rs = pool.map(work, [(rt, a.nboot) for rt in RTS], chunksize=1)
    res = {r["rt"]: r for r in rs}
    s3tsv = read_s3(HERE / f"linearity_S3_{a.stamp}.tsv")
    tab = build_tab(res, s3tsv)
    sc.write_tsv(out / f"linearity_S4_{a.stamp}.tsv", tab, ["table", "run_type", "population", "quantity", "lo", "hi", "n", "value", "err", "note"])
    pages = text_pages(res, tab)
    with PdfPages(out / f"linearity_S4_{a.stamp}.pdf") as pdf:
        s3.draw_text(pdf, "S4 clean sample: definitions, selection, caveats", pages[0], 8.5)
        curve_page(pdf, res, "both")
        s3.draw_text(pdf, "S4 bend table and secondary-pulse contribution (selection 'both')", pages[1], 6.6)
        s3.draw_text(pdf, "S4 pass fractions and argmax-away", pages[2], 6.8)
        away_page(pdf, res)
        example_page(pdf, res, "C", "S4 examples: random rows of population C with integral 40-100 (3 per run type)")
        example_page(pdf, res, "away", "S4 examples: random rows of A with raw argmax away from the main pulse (|argmax - i*| > 2), integral 40-150 (3 per run type)")
    for rt in RTS:
        c = [t for t in tab if t[0] == "check" and t[1] == rt][0]
        print(f"[s4] check {rt}: max rel. diff of B@none medians vs S3 bins est. 0 over {c[6]} bins = {c[7]:.3g}")
    for t in tab:
        if t[0] == "contrib" and t[3] == "contrib_frac_pct" and t[2] in ("A-C", "A-B") and (t[4], t[5]) in ((40.0, 82.0), (40.0, 100.0)):
            print(f"[s4] {t[1]:22s} {t[4]:.0f}-{t[5]:.0f}: ({t[2]})/A = {t[7]:.1f} +- {t[8]:.1f} %")
    print(f"[s4] done {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
