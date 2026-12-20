#!/usr/bin/env python3
"""le4_crosstalk_rejection.py -- L4 of plan_low_energy_reco_20261121: same-slot (crosstalk) coincidences and their share of the standing low-energy rejection.

    source setup_env.sh; MPLBACKEND=Agg python3 le4_crosstalk_rejection.py --rt 3p49GeV_H2 [--jobs 4] [--rebuild]     # tags cache cache/l4_tags_<rt>.npz of one run type (or --rt all)
    python3 le4_crosstalk_rejection.py --assemble [--jobs 4]                                                        # builds missing caches, writes L4_crosstalk_rejection_20261121.{pdf,tsv}
    python3 le4_crosstalk_rejection.py --selftest

Input: per-channel rows of the rawsum sample (output/pileup_rates/rawsum_sample/run_<run>.npz; keys ch_midx, ch_ev, ch_k, ch_a, ch_t, ch_chi2) of the 8 explicit RT_RUNS runs (never a glob, 24937 excluded).
Rows: PbWO4 modules, k >= 1, A_main >= 10 ADC (the 'kept' population of linearity_S3cut).  A row is one (event, module) record with up to k fitted pulses (ch_a, ch_t in ns).
Definitions (notes/plan_low_energy_reco_20261121.md D9; notes/crosstalk_figures_20261030.md; crosstalk_findings_20261107.md 2c):
  trigger pulse   main pulse of a row with A_main >= 800 ADC.
  candidate       a pulse of ANOTHER row of the same event on the same (crate, slot) (database/hycal_map.json 'daq'; PbWO4 rows only) with dt = t_cand - t_trig in [+7, +15] ns (signal window);
                  prompt core |dt| < 2 ns and the control window [+30, +38] ns are counted the same way.  Every pulse of the candidate row is a candidate pulse (a crosstalk spike can sit on a pile-up).
  classes         adjacent = |channel difference| == 1, else same-slot non-adjacent; each near (<= 1.5 pitches, pitch 20.77 mm) or far (> 1.5).  'adj_far' (channel-adjacent, spatially far) is the clean coupling.
  rejection       chi2/dof > 4 AND E < 100 MeV, E = A_main * I_m * factor (I_m: iint_wa of the run type's template bank, load_iint; factor: 'factor' of the run's calibration file, as pileup_rates.module_gain),
                  the standing selection of linearity_s4s7_common.py:95 (own copy here).  Exotic f1-f4 flags are NOT available on RS rows (they remove ~0.08 % H2 / 1.04 % Ta) and are not applied.
  rings           PbWO4 module radius edges 120, 160, 200, 300 mm -> I1, I2, I3, M, O (energy_resolution_benchmark.REGION_EDGES).  The H/T region split is not used.
Statistics: Wilson 68 % intervals (own wilson()).  Rates are fractions of pairs (trigger, same-slot partner module of the class that exist in the map) or of trigger pulses with >= 1 candidate.
Note: the fraction of rejected rows that carry a candidate tag is an UPPER bound of the crosstalk share (chance coincidences with a trigger pulse, same-slot pile-up); the control window gives the chance level
and share_net = share_sig - share_ctrl.  'adj_far' and 'far' (adj_far + nonadj_far) are the clean estimates; they sample only the part of the crosstalk paths that are channel-adjacent and far.
"""
from __future__ import annotations

import os
os.environ.setdefault("PRAD2_DATABASE_DIR", "/Users/L00338853/work/PRad/prad2evviewer/database")
import sys
import json
import time
import argparse
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / "linearity"))
import linearity_common as lc                            # noqa: E402  (read only: RT_RUNS, SAMPLE_DIR, pr_module; sets the PILEUP_* defaults)
import numpy as np                                       # noqa: E402
PR = lc.pr_module()                                      # import pileup_rates first: integral_vs_rawsum puts PYDIR on sys.path, where another pileup_rates.py lives

CACHE = HERE / "cache"
STAMP = "20261121"
OUT_PDF, OUT_TSV = HERE / f"L4_crosstalk_rejection_{STAMP}.pdf", HERE / f"L4_crosstalk_rejection_{STAMP}.tsv"
S3CUT_TSV = HERE.parent / "linearity" / "linearity_S3cut_20261119.tsv"
HYCAL_MAP = Path(os.environ["PRAD2_DATABASE_DIR"]) / "hycal_map.json"
RTS, RT_LABEL, RT_RUNS = lc.RTS, lc.RT_LABEL, lc.RT_RUNS
A_TRIG, A_KEEP, PITCH_FAR = 800.0, 10.0, 1.5
WIN = {"sig": (7.0, 15.0), "ctrl": (30.0, 38.0), "alt": (0.0, 8.0)}      # prompt: |dt| < 2; alt = supplementary window at the observed fitted-onset peak of adj_far pulses (+4 ns), not part of D9
WINS = ("sig", "ctrl", "prompt", "alt")
CLASSES = ("adj_near", "adj_far", "nonadj_near", "nonadj_far")
KINDS = ("any", "adj_near", "adj_far", "nonadj_near", "nonadj_far", "far")      # tag kinds: all classes, each class, far = adj_far | nonadj_far
NK = len(KINDS)
ABINS = np.array([800.0, 1500.0, 3000.0, 1e9])
AB_LAB = ("800-1500", "1500-3000", ">3000")
DT_EDGES = np.arange(-20.0, 61.0, 1.0)
RING_EDGES, RING_NAMES = (120.0, 160.0, 200.0, 300.0), ("I1", "I2", "I3", "M", "O")
CHI2_CUT, E_CUT_MEV = 4.0, 100.0
REF_PCT = {"0p73GeV_H2": 0.113, "2p24GeV_H2": 2.81, "3p49GeV_H2": 6.02, "2p24GeV_Ta_X17": 1.89}
EXOTIC_NOTE = "Exotic f1-f4 flags are not available on RS rows and are not applied (they remove ~0.08 % of H2 and 1.04 % of Ta channels)."


def wilson(k, n, z=1.0):
    """(p, lo err, hi err) 68 % Wilson interval (z = 1) of k of n."""
    if n <= 0:
        return np.nan, np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(p - (c - h), 0.0), max((c + h) - p, 0.0)


# ------------------------------------------------------------------------------------------------------------ maps
def daq_table():
    """Arrays over hycal_map.json entries by name: dict name -> dict(crate, slot, ch, x, y, pwo4); PbWO4 (crate, slot) group sizes from the same map."""
    out = {}
    for m in json.load(open(HYCAL_MAP)):
        out[m["n"]] = dict(crate=m["daq"]["crate"], slot=m["daq"]["slot"], ch=m["daq"]["channel"], x=m["geo"]["x"], y=m["geo"]["y"], pwo4=m["t"] == "PbWO4")
    return out


def group_sizes():
    c = {}
    for v in daq_table().values():
        if v["pwo4"]:
            c[(v["crate"], v["slot"])] = c.get((v["crate"], v["slot"]), 0) + 1
    return c


def mod_tables(names, pw):
    """Per RS module index: csid (crate*64+slot, -1 for non-PbWO4), chan, x, y, ring (0-4, -1), and nposs[m, class] = number of same-slot PbWO4 partner modules of each class."""
    d = daq_table()
    n = len(names)
    csid, ch, x, y = np.full(n, -1, np.int64), np.full(n, -1, np.int64), np.zeros(n), np.zeros(n)
    for i, nm in enumerate(names):
        v = d.get(str(nm))
        if v is not None and pw[i] and v["pwo4"]:
            csid[i], ch[i], x[i], y[i] = v["crate"] * 64 + v["slot"], v["ch"], v["x"], v["y"]
    ring = np.where(csid >= 0, np.digitize(np.hypot(x, y), RING_EDGES), -1)
    nposs = np.zeros((n, 4), np.int64)
    pitch = 20.77
    for s in np.unique(csid[csid >= 0]):
        mem = np.nonzero(csid == s)[0]
        for a in mem:
            for b in mem:
                if a != b:
                    nposs[a, pair_class(ch[a] - ch[b], np.hypot(x[a] - x[b], y[a] - y[b]) / pitch)] += 1
    return csid, ch, x, y, ring, nposs


def pair_class(dch, dist_pitch):
    """Class index of channel difference and distance in pitches (arrays or scalars)."""
    adj = np.abs(dch) == 1
    far = np.asarray(dist_pitch) > PITCH_FAR
    return np.where(adj, np.where(far, 1, 0), np.where(far, 3, 2))


def module_factor(run, names):
    """'factor' of the run's calibration file per module name (linearity_s4s7_common.module_factor, own copy)."""
    pr = lc.pr_module()
    cfg = pr.run_config(int(run))
    fac = {m["name"]: float(m.get("factor", 0.0)) for m in json.load(open(pr.DB_DIR / cfg["calib"]))}
    return np.array([fac.get(str(n), 0.0) for n in names])


def load_iint_rt(names, pw, rt):
    sys.path.insert(0, str(lc.PA))
    from integral_vs_rawsum import load_iint
    return load_iint(names, pw, rt)[0]


# ------------------------------------------------------------------------------------------------------------ per-run tagging
def process_run(job):
    """Tag one RS run.  Returns dict of aggregates (see build) plus tagged-row table.  Memory: key-by-key loads, pair work chunked per partner offset."""
    rt, run = job
    t0 = time.time()
    z = np.load(lc.SAMPLE_DIR / f"run_{run}.npz")
    names, pw = z["mod_name"], z["mod_pwo4"]
    csid, chan, mx, my, ring, nposs = mod_tables(names, pw)
    im = load_iint_rt(names, pw, rt)
    fac = module_factor(run, names)
    mi = z["ch_midx"].astype(np.int64)
    k = z["ch_k"].astype(np.int64)
    a = z["ch_a"]
    valid = np.arange(a.shape[1])[None, :] < k[:, None]
    am = np.where(valid, a, -1.0)
    ip = am.argmax(axis=1)
    amain = am.max(axis=1).astype(np.float64)
    del am
    sel = (csid[mi] >= 0) & (k >= 1) & (amain >= A_KEEP)
    rows = np.nonzero(sel)[0]
    n_all = int(sel.sum())
    # row arrays on the selection, sorted by (event, slot)
    ev = z["ch_ev"][rows].astype(np.int64)
    m_ = mi[rows]
    key = ev * 4096 + csid[m_]
    o = np.argsort(key, kind="stable")
    rows, ev, m_, key = rows[o], ev[o], m_[o], key[o]
    a_s = a[rows].astype(np.float32)
    t_s = z["ch_t"][rows].astype(np.float32)
    k_s = k[rows]
    am_s = amain[rows]
    tm_s = t_s[np.arange(rows.size), ip[rows]]
    chi2 = z["ch_chi2"][rows].astype(np.float32)
    del a, mi, k, valid, amain, ip
    e_mev = (am_s * im[m_] * np.where(fac[m_] > 0, fac[m_], np.nan)).astype(np.float32)
    rej = (chi2 > CHI2_CUT) & (e_mev < E_CUT_MEV)
    ring_s = ring[m_]
    n = rows.size
    tp = np.nonzero(am_s >= A_TRIG)[0]
    ntr = tp.size
    tidx = np.full(n, -1, np.int64)
    tidx[tp] = np.arange(ntr)
    ab_t = np.clip(np.searchsorted(ABINS, am_s[tp], side="right") - 1, 0, 2)
    # denominators
    n_poss = np.zeros((4, 3), np.int64)
    for c in range(4):
        n_poss[c] = np.bincount(ab_t, weights=nposs[m_[tp], c], minlength=3).astype(np.int64)
    n_trig_ab = np.bincount(ab_t, minlength=3)
    rowtag = np.zeros(n, np.int32)
    trig_has = np.zeros((len(WINS), 4, ntr), bool)
    pairs_cand = np.zeros((len(WINS), 4, 3), np.int64)            # [window, class, abin] pairs with >= 1 pulse in the window
    hist = np.zeros((4, 3, DT_EDGES.size - 1), np.int64)  # pulse dt histogram [class, abin, dt]
    rat_c, rat_r, rat_a, rat_dt, rat_w = [], [], [], [], []     # signal / alt window pulses: class, ratio, abin, dt, window (0 sig, 1 alt)
    self_viol = 0
    kk = np.arange(a_s.shape[1])[None, :]
    for off in list(range(-15, 0)) + list(range(1, 16)):
        q = tp + off
        ok = (q >= 0) & (q < n)
        ok[ok] = key[q[ok]] == key[tp[ok]]
        ti, ci = tp[ok], q[ok]
        if ti.size == 0:
            continue
        self_viol += int((ti == ci).sum()) + int((m_[ti] == m_[ci]).sum())
        cls = pair_class(chan[m_[ti]] - chan[m_[ci]], np.hypot(mx[m_[ti]] - mx[m_[ci]], my[m_[ti]] - my[m_[ci]]) / 20.77)
        ab = ab_t[tidx[ti]]
        dt = t_s[ci] - tm_s[ti][:, None]
        vp = (kk < k_s[ci][:, None]) & np.isfinite(dt)
        # dt histogram
        idx = np.clip(np.searchsorted(DT_EDGES, dt, side="right") - 1, -1, DT_EDGES.size - 1)
        inh = vp & (idx >= 0) & (idx < DT_EDGES.size - 1)
        flat = (cls[:, None] * 3 + ab[:, None]) * (DT_EDGES.size - 1) + idx
        hist += np.bincount(flat[inh], minlength=hist.size).reshape(hist.shape)
        for w, name in enumerate(WINS):
            if name == "prompt":
                inw = vp & (np.abs(dt) < 2.0)
            else:
                lo, hi = WIN[name]
                inw = vp & (dt >= lo) & (dt <= hi)
            has = inw.any(axis=1)
            if not has.any():
                continue
            pairs_cand[w] += np.bincount((cls[has] * 3 + ab[has]), minlength=12).reshape(4, 3)
            for c in range(4):
                trig_has[w, c, tidx[ti[has & (cls == c)]]] = True
            for kd, kn in enumerate(KINDS):
                msk = has if kn == "any" else (has & (cls == CLASSES.index(kn))) if kn in CLASSES else (has & ((cls == 1) | (cls == 3)))
                rowtag[ci[msk]] |= np.int32(1 << (w * NK + kd))
            if name in ("sig", "alt"):
                pi, pj = np.nonzero(inw)
                rat_w.append(np.full(pi.size, 0 if name == "sig" else 1, np.int8))
                rat_c.append(cls[pi].astype(np.int8))
                rat_r.append((a_s[ci[pi], pj] / am_s[ti[pi]]).astype(np.float32))
                rat_a.append(ab[pi].astype(np.int8))
                rat_dt.append(dt[pi, pj].astype(np.float32))
    # rejection decomposition: cnt[g (0 all kept, 1 rejected), ring (0-4, 5 total), bit]
    cnt = np.zeros((2, 6, len(WINS) * NK), np.int64)
    tot = np.zeros((2, 6), np.int64)
    for g, msk in enumerate((np.ones(n, bool), rej)):
        r = ring_s[msk]
        tot[g, :5] = np.bincount(r, minlength=5)
        tot[g, 5] = r.size
        for b in range(len(WINS) * NK):
            bits = ((rowtag[msk] >> b) & 1).astype(np.int64)
            cnt[g, :5, b] = np.bincount(r, weights=bits, minlength=5)
            cnt[g, 5, b] = bits.sum()
    # tagged rows: trigger rows and rows with a signal or control tag (prompt-only rows are counted, not stored)
    scmask = np.int32(sum(1 << (w * NK + kd) for w in (0, 1) for kd in range(NK)))
    keep = (am_s >= A_TRIG) | ((rowtag & scmask) != 0)
    res = dict(rt=rt, run=run, n_rows=n_all, n_trig=ntr, n_trig_ab=n_trig_ab, n_poss=n_poss, trig_has=trig_has.sum(axis=2), pairs_cand=pairs_cand, hist=hist,
               cnt=cnt, tot=tot, self_viol=self_viol, wall=time.time() - t0,
               rat_c=np.concatenate(rat_c) if rat_c else np.zeros(0, np.int8), rat_r=np.concatenate(rat_r) if rat_r else np.zeros(0, np.float32),
               rat_a=np.concatenate(rat_a) if rat_a else np.zeros(0, np.int8), rat_dt=np.concatenate(rat_dt) if rat_dt else np.zeros(0, np.float32), rat_w=np.concatenate(rat_w) if rat_w else np.zeros(0, np.int8),
               row_run=np.full(keep.sum(), run, np.int32), row_ev=ev[keep].astype(np.int32), row_midx=m_[keep].astype(np.int16), row_amain=am_s[keep].astype(np.float32),
               row_tmain=tm_s[keep], row_chi2=chi2[keep], row_e=e_mev[keep], row_tag=rowtag[keep], row_trig=(am_s[keep] >= A_TRIG))
    return res


def build(rt, jobs, rebuild):
    f = CACHE / f"l4_tags_{rt}.npz"
    if f.exists() and not rebuild:
        return f
    CACHE.mkdir(exist_ok=True)
    return build_many([rt], jobs, rebuild)[rt]


def build_many(rts, jobs, rebuild=True):
    todo = [(rt, run) for rt in rts for run in RT_RUNS[rt] if rebuild or not (CACHE / f"l4_tags_{rt}.npz").exists()]
    t0 = time.time()
    if jobs > 1 and len(todo) > 1:
        with mp.get_context("fork").Pool(min(jobs, len(todo))) as p:
            out = p.map(process_run, todo, chunksize=1)
    else:
        out = [process_run(j) for j in todo]
    paths = {}
    for rt in rts:
        rs = [r for r in out if r["rt"] == rt]
        if not rs:
            paths[rt] = CACHE / f"l4_tags_{rt}.npz"
            continue
        sums = {k: sum(r[k] for r in rs) for k in ("n_rows", "n_trig", "n_trig_ab", "n_poss", "trig_has", "pairs_cand", "hist", "cnt", "tot", "self_viol")}
        cat = {k: np.concatenate([r[k] for r in rs]) for k in rs[0] if k.startswith("rat_") or k.startswith("row_")}
        path = CACHE / f"l4_tags_{rt}.npz"
        np.savez_compressed(path, runs=np.array([r["run"] for r in rs]), n_rows_run=np.array([r["n_rows"] for r in rs]), n_trig_run=np.array([r["n_trig"] for r in rs]),
                            wall_s=np.array([r["wall"] for r in rs]), **sums, **cat)
        paths[rt] = path
        print(f"[{rt}] runs {[r['run'] for r in rs]} rows {sums['n_rows']} triggers {sums['n_trig']} cache {path.stat().st_size / 1e6:.1f} MB, run wall {[round(r['wall']) for r in rs]} s", flush=True)
    print(f"build wall {time.time() - t0:.0f} s", flush=True)
    return paths


# ------------------------------------------------------------------------------------------------------------ tables
def load_tags(rt):
    z = np.load(CACHE / f"l4_tags_{rt}.npz")
    return {k: z[k] for k in z.files if not k.startswith("row_")}


def bit(w, kind):
    return WINS.index(w) * NK + KINDS.index(kind)


def pct_row(rows, table, rt, key, quantity, k, n):
    """Append value (percent) with symmetric value_err and the two Wilson sides as separate rows; returns (pct, lo, hi)."""
    p, lo, hi = wilson(float(k), float(n))
    rows.append((table, rt, key, quantity, 100 * p, 100 * 0.5 * (lo + hi), int(n)))
    rows.append((table, rt, key, quantity + "_wilson_err_lo", 100 * lo, 0.0, int(n)))
    rows.append((table, rt, key, quantity + "_wilson_err_hi", 100 * hi, 0.0, int(n)))
    return 100 * p, 100 * lo, 100 * hi


def median_err(x, nb=200, seed=1):
    x = np.asarray(x, float)
    if x.size == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    if x.size > 200000:
        x = rng.choice(x, 200000, replace=False)
    m = np.median(x)
    bs = [np.median(rng.choice(x, x.size)) for _ in range(nb)]
    return m, float(np.std(bs))


def analyse(rt, d, rows, S):
    """Rates, ratios, decomposition of one run type; appends TSV rows, fills S[rt] with the numbers the PDF uses."""
    o = S[rt] = {}
    n_poss, ntr = d["n_poss"], int(d["n_trig"])
    pc, th = d["pairs_cand"], d["trig_has"]
    # (1) candidate rates
    rate = {}
    for w, wn in enumerate(WINS):
        for c, cn in enumerate(CLASSES):
            rate[(wn, cn, "pair")] = pct_row(rows, "cand_rate", rt, f"{cn}/{wn}", "pair_pct", pc[w, c].sum(), n_poss[c].sum())
            rate[(wn, cn, "trig")] = pct_row(rows, "cand_rate", rt, f"{cn}/{wn}", "trigger_pct", th[w, c], ntr)
        rate[(wn, "same_slot", "pair")] = pct_row(rows, "cand_rate", rt, f"same_slot/{wn}", "pair_pct", pc[w].sum(), n_poss.sum())
        rate[(wn, "far", "pair")] = pct_row(rows, "cand_rate", rt, f"far/{wn}", "pair_pct", pc[w, 1].sum() + pc[w, 3].sum(), n_poss[1].sum() + n_poss[3].sum())
        rows.append(("cand_rate", rt, f"same_slot/{wn}", "pairs_with_candidate", float(pc[w].sum()), 0.0, int(n_poss.sum())))
    for ab in range(3):
        for c, cn in enumerate(CLASSES):
            for w, wn in enumerate(WINS[:2]):
                pct_row(rows, "cand_rate_by_amp", rt, f"{cn}/{wn}/A{AB_LAB[ab]}", "pair_pct", pc[w, c, ab], n_poss[c, ab])
    o["rate"] = rate
    rows.append(("counts", rt, "all", "n_kept_rows", float(d["n_rows"]), 0.0, int(d["n_rows"])))
    rows.append(("counts", rt, "all", "n_trigger_pulses", float(ntr), 0.0, ntr))
    for ab in range(3):
        rows.append(("counts", rt, f"A{AB_LAB[ab]}", "n_trigger_pulses", float(d["n_trig_ab"][ab]), 0.0, ntr))
    # control / signal ratio
    ctl = {}
    for cn, ks in (("same_slot", slice(None)), ("adj_far", [1]), ("far", [1, 3]), ("adj_near", [0])):
        ks_ = np.arange(4)[ks] if not isinstance(ks, list) else np.array(ks)
        ks_ = np.atleast_1d(ks_)
        ks_n, ks_d = pc[0][ks_].sum(), n_poss[ks_].sum()
        kc_n = pc[1][ks_].sum()
        r = kc_n / ks_n if ks_n > 0 else np.nan
        er = r * np.sqrt(1 / max(kc_n, 1) + 1 / max(ks_n, 1)) if ks_n > 0 else np.nan
        ctl[cn] = (r, er, int(kc_n), int(ks_n))
        rows.append(("control", rt, cn, "ctrl_over_sig_ratio", r, er, int(ks_n)))
    o["ctl"] = ctl
    ctl_alt = {}
    for cn, ks_ in (("same_slot", [0, 1, 2, 3]), ("adj_far", [1]), ("far", [1, 3])):
        ks_n, kc_n = pc[3][ks_].sum(), pc[1][ks_].sum()
        r = kc_n / ks_n if ks_n > 0 else np.nan
        er = r * np.sqrt(1 / max(kc_n, 1) + 1 / max(ks_n, 1)) if ks_n > 0 else np.nan
        ctl_alt[cn] = (r, er, int(kc_n), int(ks_n))
        rows.append(("control", rt, cn + "/alt", "ctrl_over_alt_ratio", r, er, int(ks_n)))
    o["ctl_alt"] = ctl_alt
    # (2) amplitude ratio (signal window pulses, in percent of the trigger amplitude)
    amp = {}
    for wi, wtag in ((0, ""), (1, "alt/")):
        for c, cn in enumerate(CLASSES):
            for ab in list(range(3)) + [-1]:
                m = (d["rat_w"] == wi) & (d["rat_c"] == c) & ((d["rat_a"] == ab) if ab >= 0 else True)
                med, er = median_err(100 * d["rat_r"][m])
                lab = "all" if ab < 0 else f"A{AB_LAB[ab]}"
                rows.append(("amp_ratio", rt, f"{wtag}{cn}/{lab}", "median_pct_of_trigger", med, er, int(m.sum())))
                amp[(cn, ab) if wi == 0 else ("alt", cn, ab)] = (med, er, int(m.sum()))
    o["amp"] = amp
    # (3) dt histogram per class (all trigger amplitudes)
    o["hist"] = d["hist"]
    # (4) rejection decomposition
    cnt, tot = d["cnt"], d["tot"]
    dec = {}
    for ri in range(6):
        rn = "all" if ri == 5 else RING_NAMES[ri]
        nk, nr = int(tot[0, ri]), int(tot[1, ri])
        r_rej = pct_row(rows, "rejection", rt, rn, "rejected_pct_of_kept", nr, nk)
        dec[(rn, "rej")] = r_rej
        for kn in ("any", "adj_far", "far", "adj_near"):
            sg, ct, pr_ = cnt[1, ri, bit("sig", kn)], cnt[1, ri, bit("ctrl", kn)], cnt[1, ri, bit("prompt", kn)]
            s = pct_row(rows, "rejection", rt, f"{rn}/{kn}", "share_sig_pct_of_rejected", sg, nr)
            c_ = pct_row(rows, "rejection", rt, f"{rn}/{kn}", "share_ctrl_pct_of_rejected", ct, nr)
            pct_row(rows, "rejection", rt, f"{rn}/{kn}", "share_prompt_pct_of_rejected", pr_, nr)
            pct_row(rows, "rejection", rt, f"{rn}/{kn}", "share_alt_pct_of_rejected", cnt[1, ri, bit("alt", kn)], nr)
            net = s[0] - c_[0]
            err = float(np.hypot(0.5 * (s[1] + s[2]), 0.5 * (c_[1] + c_[2])))
            rows.append(("rejection", rt, f"{rn}/{kn}", "share_net_pct_of_rejected", net, err, nr))
            nok_sig, nok_n = cnt[0, ri, bit("sig", kn)] - sg, nk - nr
            pct_row(rows, "rejection", rt, f"{rn}/{kn}", "tagged_sig_pct_of_accepted", nok_sig, nok_n)
            dec[(rn, kn)] = (s, c_, net, err)
        # residual rejection rate: rejected rows without a candidate tag, per kept row
        for kn in ("any", "adj_far", "far"):
            left = nr - cnt[1, ri, bit("sig", kn)]
            dec[(rn, "res_" + kn)] = pct_row(rows, "rejection", rt, f"{rn}/{kn}", "residual_rejected_pct_of_kept", left, nk)
        rows.append(("rejection", rt, rn, "n_rejected", float(nr), 0.0, nk))
    o["dec"] = dec
    pa, la, ha = wilson(float(cnt[1, 5, bit("alt", "far")]), float(max(int(tot[1, 5]), 1)))
    o["alt_far"] = fmt((100 * pa, 100 * la, 100 * ha), prec=3)
    ref = REF_PCT[rt]
    o["ref"] = ref
    rows.append(("rejection", rt, "all", "reference_S3cut_pct", ref, 0.0, int(tot[0, 5])))
    return o


def read_s3cut_ref():
    """Reference rates from linearity_S3cut TSV (exact, base kept) for the report; falls back to REF_PCT."""
    out = {}
    try:
        for ln in open(S3CUT_TSV):
            p = ln.rstrip("\n").split("\t")
            if p[0] == "pop_frac" and p[2] == "chi2" and p[3] == "removed_pct_exact" and p[9].startswith("base kept"):
                out[p[1]] = (float(p[7]), float(p[8]))
    except OSError:
        pass
    return out


def verdict(S):
    """Acceptance checks.  Returns list of (id, text, passed, detail)."""
    res = []
    # A1: far-adjacent coupling 1.0-1.4 % within uncertainties (rt with >= 20 pairs in the pooled bin)
    det, okall, nchk = [], True, 0
    for rt in RTS:
        med, er, n = S[rt]["amp"][("adj_far", -1)]
        if n >= 20:
            nchk += 1
            ok = (med + er >= 1.0) and (med - er <= 1.4)
            okall &= ok
            det.append(f"{RT_LABEL[rt]} {med:.2f}+-{er:.2f} % (n {n}){'' if ok else ' FAIL'}")
        else:
            det.append(f"{RT_LABEL[rt]} n {n} (<20, not tested)")
    alt = []
    for rt in RTS:
        med, er, n = S[rt]["amp"][("alt", "adj_far", -1)]
        alt.append(f"{RT_LABEL[rt]} {med:.2f}+-{er:.2f} % (n {n})")
    det.append("| supplementary window [0,+8] ns: " + "; ".join(alt))
    res.append(("A1", "far-pair adjacent-channel coupling in 1.0-1.4 % (median, dt in [+7,+15] ns, A_trig >= 800)", okall and nchk > 0, "; ".join(det)))
    # A2: control < 1/3 signal at 2.24 and 3.49 GeV (H2), same-slot pairs and adj_far
    det, okall = [], True
    for rt in ("2p24GeV_H2", "3p49GeV_H2"):
        for cn in ("same_slot", "adj_far"):
            r, er, kc, ks = S[rt]["ctl"][cn]
            ok = bool(r + er < 1 / 3) if np.isfinite(r) else False
            okall &= ok
            det.append(f"{RT_LABEL[rt]} {cn}: ctrl/sig {r:.3f}+-{er:.3f} ({kc}/{ks}){'' if ok else ' FAIL'}")
    res.append(("A2", "control window [+30,+38] candidate fraction < 1/3 of signal window at 2.24 and 3.49 GeV", okall, "; ".join(det)))
    # A3: shares with Wilson intervals and residual per run type (existence and finiteness)
    det, okall = [], True
    for rt in RTS:
        s = S[rt]["dec"][("all", "far")][0]
        a = S[rt]["dec"][("all", "any")][0]
        rr = S[rt]["dec"][("all", "res_any")]
        ok = all(np.isfinite(v) for v in (*s, *a, *rr))
        okall &= ok
        det.append(f"{RT_LABEL[rt]}: share any {a[0]:.3f} (-{a[1]:.3f}/+{a[2]:.3f}) %, far {s[0]:.3f} (-{s[1]:.3f}/+{s[2]:.3f}) %, residual {rr[0]:.4f} %")
    res.append(("A3", "crosstalk share of the rejection with Wilson intervals per run type and residual rejection recomputed", okall, "; ".join(det)))
    return res


# ------------------------------------------------------------------------------------------------------------ PDF
def fmt(p, with_err=True, prec=2):
    return f"{p[0]:.{prec}f} (-{p[1]:.{prec}f}/+{p[2]:.{prec}f})"


def make_pdf(S, rows, results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    cols = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd"]
    with PdfPages(OUT_PDF) as pdf:
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.04, 0.965, "L4: same-slot crosstalk coincidences and their share of the low-energy rejection (2026-11-21)", fontsize=13, weight="bold", va="top")
        y = 0.925
        fig.text(0.04, y, "Acceptance verdict", fontsize=11, weight="bold", va="top")
        y -= 0.03
        for aid, text, ok, detail in results:
            fig.text(0.04, y, f"{aid}  {'PASS' if ok else 'FAIL'}", fontsize=10, weight="bold", color="#2ca02c" if ok else "#d62728", va="top")
            fig.text(0.13, y, text, fontsize=9, va="top")
            y -= 0.022
            import textwrap
            for ln in textwrap.wrap(detail, 150):
                fig.text(0.13, y, ln, fontsize=7.5, va="top", family="monospace")
                y -= 0.017
            y -= 0.012
        fig.text(0.04, y, "Rejected = chi2/dof > 4 and E < 100 MeV; share = rejected rows that are a same-slot candidate (signal window dt in [+7,+15] ns of an A >= 800 ADC trigger pulse);", fontsize=8, va="top")
        y -= 0.017
        fig.text(0.04, y, "'far' = spatially far (> 1.5 pitches) same-slot pairs (clean estimate), 'any' = all same-slot candidates (upper bound).  Wilson 68 % intervals in brackets.", fontsize=8, va="top")
        y -= 0.025
        hdr = f"{'run type':18s}{'rej % kept':>20s}{'ref S3cut %':>12s}{'share any %':>24s}{'share far %':>24s}{'ctrl far %':>22s}{'residual(any) %':>22s}{'residual(far) %':>22s}"
        fig.text(0.02, y, hdr, fontsize=6.4, va="top", family="monospace")
        y -= 0.018
        for rt in RTS:
            D = S[rt]["dec"]
            line = (f"{RT_LABEL[rt]:18s}{fmt(D[('all','rej')], prec=3):>20s}{S[rt]['ref']:>12.3f}{fmt(D[('all','any')][0], prec=3):>24s}{fmt(D[('all','far')][0], prec=3):>24s}"
                    f"{fmt(D[('all','far')][1], prec=3):>22s}{fmt(D[('all','res_any')], prec=3):>22s}{fmt(D[('all','res_far')], prec=3):>22s}")
            fig.text(0.02, y, line, fontsize=6.4, va="top", family="monospace")
            y -= 0.018
        y -= 0.012
        notes = [EXOTIC_NOTE,
                 "0.73 GeV: crosstalk is absent above about 60 ADC and the far stratum is sparse, so the 0.73 GeV share is an upper limit (read together with its control-window value).",
                 "Tagged share is an upper bound of the crosstalk share: chance coincidences (control window) and in-slot pile-up also tag rows; share_net = share_sig - share_ctrl is in the TSV.",
                 "Candidates include every pulse of a same-slot row of the same event; cross-crate crosstalk (open since 2026-10-30) is not covered.",
                 "Slot adjacency and geometric adjacency are degenerate: only 'far' classes isolate coupling from shower leakage.  Rows: PbWO4, A_main >= 10 ADC, exotic f1-f4 not applied.",
                 "E = A_main * I_m * factor (template integral and run calibration factor, as the linearity S4-S7 cut).  Runs: the 8 explicit RT_RUNS (24937 excluded)."]
        alt = "; ".join(f"{RT_LABEL[rt]} {fmt(S[rt]['dec'][('all', 'far')][0], prec=3)} -> alt-window {S[rt]['alt_far']}" for rt in RTS)
        notes.insert(0, "Fitted-onset dt of far-adjacent pulses peaks at about +4 ns (page 3), not +12 ns (that is the peak-to-peak delay): the D9 window [+7,+15] only samples the tail, so the coupling "
                        "and shares in D9 are low; supplementary window [0,+8] ns (TSV 'alt'): far share % sig -> alt: " + alt + ".")
        for nline in notes:
            fig.text(0.04, y, "- " + nline, fontsize=7.2, va="top")
            y -= 0.019
        pdf.savefig(fig)
        plt.close(fig)
        # page 2: rates
        fig, ax = plt.subplots(1, 2, figsize=(11, 5.5))
        xs = np.arange(len(CLASSES))
        for j, rt in enumerate(RTS):
            for w, (a_, wn, hatch) in enumerate(zip(ax, ("sig", "ctrl"), (None, "//"))):
                v = [S[rt]["rate"][(wn, cn, "pair")] for cn in CLASSES]
                a_.errorbar(xs + 0.12 * (j - 1.5), [p[0] for p in v], yerr=[[p[1] for p in v], [p[2] for p in v]], fmt="o", color=cols[j], label=RT_LABEL[rt])
        for a_, wn in zip(ax, ("signal [+7,+15] ns", "control [+30,+38] ns")):
            a_.set_xticks(xs)
            a_.set_xticklabels(CLASSES, rotation=15)
            a_.set_ylabel("pairs with a candidate pulse (%)")
            a_.set_title(f"candidate rate per (trigger, same-slot partner), {wn}", fontsize=9)
            a_.set_yscale("symlog", linthresh=0.01)
            a_.grid(alpha=0.3)
        ax[0].legend(fontsize=8)
        pdf.savefig(fig)
        plt.close(fig)
        # page 3: dt histograms
        fig, axs = plt.subplots(2, 2, figsize=(11, 8), sharex=True)
        ctr = 0.5 * (DT_EDGES[1:] + DT_EDGES[:-1])
        for a_, rt, in zip(axs.ravel(), RTS):
            h = S[rt]["hist"].sum(axis=1)
            for c, cn in enumerate(CLASSES):
                npss = max(int(S[rt]["n_poss_c"][c]), 1)
                a_.step(ctr, h[c] / npss, where="mid", label=cn)
            a_.axvspan(*WIN["sig"], color="y", alpha=0.2)
            a_.axvspan(*WIN["ctrl"], color="gray", alpha=0.2)
            a_.set_yscale("log")
            a_.set_title(RT_LABEL[rt], fontsize=9)
            a_.set_ylabel("pulses per possible pair per ns")
            a_.grid(alpha=0.3)
        axs[0, 0].legend(fontsize=7)
        for a_ in axs[1]:
            a_.set_xlabel("dt = t_cand - t_trig (ns)")
        pdf.savefig(fig)
        plt.close(fig)
        # page 4: amplitude ratio
        fig, ax = plt.subplots(1, 2, figsize=(11, 5.5))
        for j, rt in enumerate(RTS):
            for c, cn in enumerate(("adj_far", "adj_near")):
                xs_ = np.arange(3) + 0.1 * (j - 1.5)
                v = [S[rt]["amp"][(cn, ab)] for ab in range(3)]
                ok = np.array([q[2] >= 20 for q in v])
                ax[c].errorbar(xs_[ok], np.array([q[0] for q in v])[ok], yerr=np.array([q[1] for q in v])[ok], fmt="o", color=cols[j], label=RT_LABEL[rt])
        for a_, t in zip(ax, ("adjacent channel, far (> 1.5 pitch): coupling", "adjacent channel, near (shower leakage mixed in)")):
            a_.axhspan(1.0, 1.4, color="g", alpha=0.15)
            a_.set_xticks(range(3))
            a_.set_xticklabels(AB_LAB)
            a_.set_xlabel("trigger amplitude (ADC)")
            a_.set_ylabel("median A_cand / A_trig (%), dt in [+7,+15]")
            a_.set_title(t, fontsize=9)
            a_.grid(alpha=0.3)
        ax[0].legend(fontsize=8)
        pdf.savefig(fig)
        plt.close(fig)
        # page 5: share per ring
        fig, ax = plt.subplots(1, 2, figsize=(11, 5.5))
        for j, rt in enumerate(RTS):
            for a_, kn in zip(ax, ("any", "far")):
                v = [S[rt]["dec"][(rn, kn)][0] for rn in RING_NAMES]
                a_.errorbar(np.arange(5) + 0.1 * (j - 1.5), [p[0] for p in v], yerr=[[p[1] for p in v], [p[2] for p in v]], fmt="o", color=cols[j], label=RT_LABEL[rt])
                vc = [S[rt]["dec"][(rn, kn)][1] for rn in RING_NAMES]
                a_.plot(np.arange(5) + 0.1 * (j - 1.5), [p[0] for p in vc], "x", color=cols[j])
        for a_, t in zip(ax, ("any same-slot candidate", "far (> 1.5 pitch) candidates")):
            a_.set_xticks(range(5))
            a_.set_xticklabels(RING_NAMES)
            a_.set_ylabel("rejected rows that are candidates (%)   x = control window")
            a_.set_title(t, fontsize=9)
            a_.grid(alpha=0.3)
        ax[0].legend(fontsize=8)
        fig.text(0.02, 0.01, "Rings here are pure radius bins (120/160/200/300 mm; H and T modules fall into I1..O), not BM.module_regions: not directly comparable to L1/L3 ring rows.", fontsize=7)
        pdf.savefig(fig)
        plt.close(fig)
        # page 6: rejection rate and residual per ring
        fig, ax = plt.subplots(1, 2, figsize=(11, 5.5))
        for j, rt in enumerate(RTS):
            v = [S[rt]["dec"][(rn, "rej")] for rn in RING_NAMES]
            ax[0].errorbar(np.arange(5) + 0.1 * (j - 1.5), [p[0] for p in v], yerr=[[p[1] for p in v], [p[2] for p in v]], fmt="o", color=cols[j], label=RT_LABEL[rt])
            r2 = [S[rt]["dec"][(rn, "res_any")] for rn in RING_NAMES]
            ax[1].errorbar(np.arange(5) + 0.1 * (j - 1.5), [p[0] for p in r2], yerr=[[p[1] for p in r2], [p[2] for p in r2]], fmt="s", color=cols[j], label=RT_LABEL[rt])
        for a_, t in zip(ax, ("rejected rows (% of kept)", "residual: rejected without any same-slot candidate (% of kept)")):
            a_.set_xticks(range(5))
            a_.set_xticklabels(RING_NAMES)
            a_.set_yscale("log")
            a_.set_title(t, fontsize=9)
            a_.grid(alpha=0.3)
        ax[0].legend(fontsize=8)
        fig.text(0.02, 0.01, "Rings: pure radius bins (H/T modules fall into I1..O), not BM.module_regions; not directly comparable to L1/L3 ring rows.", fontsize=7)
        pdf.savefig(fig)
        plt.close(fig)


def write_tsv(rows):
    def f(v):
        if isinstance(v, (float, np.floating)):
            return "nan" if not np.isfinite(v) else f"{v:.6g}"
        return str(v)
    with open(OUT_TSV, "w") as fh:
        fh.write("\t".join(("table", "run_type", "key", "quantity", "value", "value_err", "n")) + "\n")
        for r in rows:
            fh.write("\t".join(f(v) for v in r) + "\n")


def assemble(jobs, rebuild=False):
    CACHE.mkdir(exist_ok=True)
    missing = [rt for rt in RTS if rebuild or not (CACHE / f"l4_tags_{rt}.npz").exists()]
    if missing:
        build_many(missing, jobs, True)
    rows, S = [], {}
    for rt in RTS:
        d = load_tags(rt)
        analyse(rt, d, rows, S)
        S[rt]["n_poss_c"] = d["n_poss"].sum(axis=1)
    results = verdict(S)
    for aid, text, ok, detail in results:
        rows.append(("acceptance", "all", aid, "pass" if ok else "fail", float(ok), 0.0, 0))
    write_tsv(rows)
    make_pdf(S, rows, results)
    for aid, text, ok, detail in results:
        print(f"{aid} {'PASS' if ok else 'FAIL'}: {text}\n    {detail}")
    return S, rows, results


# ------------------------------------------------------------------------------------------------------------ selftest
def selftest():
    bad = 0

    def check(name, cond, info=""):
        nonlocal bad
        print(f"[{'ok' if cond else 'FAIL'}] {name} {info}")
        bad += (not cond)
    g = group_sizes()
    check("daq_groups: PbWO4 (crate, slot) groups have <= 16 channels", max(g.values()) <= 16, f"(max {max(g.values())}, {len(g)} groups)")
    for rt in RTS:
        if not (CACHE / f"l4_tags_{rt}.npz").exists():
            build_many([rt], 4, True)
    viol = sum(int(load_tags(rt)["self_viol"]) for rt in RTS)
    check("self_exclusion: trigger row never its own candidate (same row or same module)", viol == 0, f"(violations {viol})")
    d = load_tags("3p49GeV_H2")
    ps, pcn = d["pairs_cand"][0].sum(), d["pairs_cand"][1].sum()
    check("control_window: candidate rate in [+30,+38] below signal window at 3.49 GeV", pcn < ps, f"(sig {ps}, ctrl {pcn}, ratio {pcn / max(ps, 1):.3f})")
    rows, S = [], {}
    for rt in RTS:
        analyse(rt, load_tags(rt), rows, S)
    rate_rows = [r for r in rows if ("_pct" in r[3]) and not r[3].endswith(("_lo", "_hi")) and not r[3].startswith(("share_net", "reference")) and r[0] in ("cand_rate", "cand_rate_by_amp", "rejection")]
    names = {(r[0], r[1], r[2], r[3]) for r in rows}
    ok = all(np.isfinite(r[5]) or r[6] == 0 or not np.isfinite(r[4]) for r in rate_rows) and all(((r[0], r[1], r[2], r[3] + "_wilson_err_lo") in names and (r[0], r[1], r[2], r[3] + "_wilson_err_hi") in names) for r in rate_rows)
    check("wilson columns present on every rate row", ok and len(rate_rows) > 0, f"({len(rate_rows)} rate rows; failing {[r[:4] for r in rate_rows if not np.isfinite(r[5])][:3]})")
    w0 = wilson(0, 10)
    check("wilson(0, 10): p = 0, lower error 0, upper 68 % error 0.09", w0[0] == 0 and w0[1] == 0 and abs(w0[2] - 0.0909) < 0.001, f"({w0})")
    print("selftest", "FAILED" if bad else "passed")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rt", choices=RTS + ["all"], help="build the tags cache of this run type ('all' = every run type)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--assemble", action="store_true", help="analyse the four caches (building missing ones) and write the PDF and TSV")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    if a.selftest:
        sys.exit(selftest())
    if a.rt:
        CACHE.mkdir(exist_ok=True)
        build_many(RTS if a.rt == "all" else [a.rt], a.jobs, a.rebuild)
    if a.assemble:
        assemble(a.jobs, a.rebuild)
        print(f"wrote {OUT_PDF} and {OUT_TSV}")
    if not (a.rt or a.assemble):
        ap.print_help()
    print(f"wall {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
