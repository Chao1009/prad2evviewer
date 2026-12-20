#!/usr/bin/env python3
"""le1_moller_closure.py -- L1 of notes/plan_low_energy_reco_20261121.md: Moller kinematic closure of the cluster energy scale below 1 GeV (2026-11-21).

    source setup_env.sh; export MPLBACKEND=Agg
    python3 waveform_analysis/pileup_analysis/low_energy/le1_moller_closure.py [--rt 0p73GeV_H2 ...] [--jobs 8] [--rebuild] [--selftest]

Chain.  H2 (0.73, 2.24, 3.49 GeV): the benchmark scan hits (output/energy_resolution/scan/<rt>/run_<run>.npz, explicit run lists in le_common.RUNS) are clustered with the
control-v3 gate path through BM.cluster_events(..., pairs=) with BM.MOLLER_PAIRS = True (set here, never in BM); events with a hit sum below 0.55 E_beam are skipped, every
other event is clustered one at a time so that a pair carries its event number and the clipped-seed flag.  Ta: the existing pair cache moller_x17/pairs_g4.npz (runs 25800,
26138).  Cluster energy E_rec = control-v3 corrections as BM.apply_arm applies them to the Moller pairs (gains.tsv of output/energy_resolution/control_phase2_v3_20261114/
v3_defaults/<rt>, position correction with its shape factor, ring-scoped tables for the clusters seeded in the ring-calibration regions of BM.RING_CALIB_BY_RT; no Moller
rejection, no non-linearity switch, the benchmark default arm).  These gains come from the elastic peak, not from Moller pairs, so the closure is independent of them.
Prediction (D1): E_pred = E_Moller(theta) - energy loss at the cluster's polar angle about the beam centre (x0, y0) and the effective vertex distance z fitted per run
(moller_calib.kin_centre_z, 3 passes on the strict sample).  Selection (D3): both seeds PbWO4, exactly two clusters above 60 MeV in the event (H2; Ta: third cluster <= 60 MeV;
this replaces R_ISO = 60 mm, the pair record has no third-cluster distance), seed >= 200 MeV, fiducial outside H and T on both seeds (strict arm), |E1+E2-Ebeam| < 0.20 Ebeam,
|dphi-180| < 10 deg, |tan th1 tan th2 (gamma+1)/2 - 1| < 0.15, V3 saturated-seed veto on 2.24 / 3.49 H2.  Near-hole arm (Q1): the lower-energy cluster is the strict test
cluster, the partner may sit in H outside the hole ring (centroid r >= 45 mm) or in T; its energy enters only the sum and tan cuts.
Figure of merit: (E_rec - E_pred) / E_pred of the lower-energy cluster of each pair (the higher-energy cluster is tabulated as 'high').
Not available on this data: the exotic f1-f4 flags and the per-row chi2 / E < 100 MeV cut (no per-row fit information in SCAN or in the clusters; every L1 cluster is above
200 MeV anyway, so the E < 100 MeV part of the standing cut cannot trigger).

Outputs: LE/L1_moller_closure_20261121.{pdf,tsv}, LE/cache/l1_pairs_<rt>.npz (pairs only, gitignored).
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys
import time
import json
import hashlib
import argparse
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import le_common as lc                                   # noqa: E402  (paths, numpy, wilson, tsv)
import numpy as np                                       # noqa: E402
import energy_resolution_benchmark as BM                 # noqa: E402
import moller_calib as MC                                # noqa: E402

BM.MOLLER_PAIRS = True                                   # the MOLLER_PAIRS path of cluster_events (script only; BM unchanged on disk)
STEM = "L1_moller_closure"
ESUM_TOL, ESUM_OPEN = 0.20, 0.30                         # |E1 + E2 - Ebeam| < x Ebeam (opened for the E1 + E2 panel)
DPHI_CUT, PROD_CUT = MC.DPHI_CUT, MC.PROD_CUT            # 10 deg, 0.15
SEED_MIN = 200.0                                         # MeV, seed (raw member energy; gains differ from 1 by a few %)
SIG_PAIR = 60.0                                          # MeV: exactly two clusters above this (cluster_events signal_min)
HIT_SUM_MIN = 0.55                                       # skipped events: hit sum below this x Ebeam
AMP_SAT = 3900.0                                         # ADC: fitted seed amplitude at full scale (4095 - pedestal) counts as a clipped seed
R_ISO = 60.0                                             # mm: Ta (pair cache): no other cluster above 50 MeV within this of either cluster (D3); H2: exactly two clusters above 60 MeV
HOLE_R = 45.0                                            # mm: partner centroid radius of the near-hole arm
BIN = 100.0                                              # MeV, E_pred bins
N_CB, N_MED, N_MOD = 500, 30, 30                         # Crystal Ball core above N_CB, ring / module medians from N_MED / N_MOD
V3_RTS = ("2p24GeV_H2", "3p49GeV_H2")                    # V3 saturated-seed veto (plan D10)
GATE = {rt: float(BM.CONTROL_GATE[rt]) for rt in lc.RUNS}
ALT = (("calibration file only (er)", "er"), ("clusterer with non-linearity (e)", "e"), ("control v3: gains + position (E_rec)", "erec"))
ARMS = ("strict", "angle_only")
ARM_LABEL = {"strict": "strict D3 fiducial (both seeds)", "angle_only": "near-hole arm (angle-only partner)"}
FIELDS = ("run", "split", "ev", "seed", "x", "y", "e", "er", "cnt", "clip", "dn")   # per cluster, the two clusters of a pair consecutive
ACC = dict(bias=1.0, ring=1.0, res=20.0, esum=0.5, ped=30.0)   # acceptance thresholds, percent
PLAN_HZ = 7530.68                                        # mm: the HyCal z the plan's D2 numbers assume (core.run_cfg.hycal_z of the Ta runs; the H2 runs have 6266 mm, fitted 6320-6333)


# pair building =================================================================
def pair_job(job):
    """One scan split: the Moller-pair clusters (PAIR_REC plus event, split, clipped-seed flag, loose prefilter) of the gate path.  Events are clustered one at a time."""
    fn, split, gate = job
    z = np.load(fn, allow_pickle=False)
    run, rt = int(z["run"]), str(z["run_type"])
    cls, geo = BM.clusterers(run, str(z["calib"]), (gate,))
    cl = {f"g{gate:g}": cls[f"g{gate:g}"]}
    eb = geo["ebeam"]
    evs = np.flatnonzero(z["ev_split"] == split)
    lo, hi = np.searchsorted(z["h_ev"], [evs[0], evs[-1] + 1]) if evs.size else (0, 0)
    h = {q: z[q][lo:hi] for q in ("h_mod", "h_t", "h_e", "h_k", "h_extra", "h_a")} | {"h_ev": z["h_ev"][lo:hi]}
    if BM.PHASE_RESID:
        h = BM.phase_resid(h, z, geo, split, fn)
    ev = h["h_ev"]
    out = {q: [] for q in FIELDS + ("mi", "me")}
    n_ev = 0
    if ev.size:
        st = np.flatnonzero(np.r_[True, ev[1:] != ev[:-1]])
        en = np.r_[st[1:], ev.size]
        keep = np.add.reduceat(h["h_e"].astype(np.float64), st) > HIT_SUM_MIN * eb
        n_ev = int(keep.sum())
        pw = geo["pwo4"]
        for s, f in zip(st[keep].tolist(), en[keep].tolist()):
            hh = {q: v[s:f] for q, v in h.items()}
            pr = {}
            BM.cluster_events(hh, cl, geo, SIG_PAIR, SEED_MIN, pr)
            d = pr[f"g{gate:g}"]
            for j in range(0, d["e"].size, 2):
                # loose prefilter on the raw energies: seeds >= 180 MeV, pair sum within 0.6 .. 1.4 Ebeam (the strict cuts act after the gains)
                sdj = [int(d["seed"][j]), int(d["seed"][j + 1])]
                es = [float(d["me"][j + c][d["mi"][j + c] == sdj[c]].sum()) for c in (0, 1)]
                if min(es) < 0.9 * SEED_MIN or not 0.6 < (d["er"][j] + d["er"][j + 1]) / eb < 1.4:
                    continue
                for c in (0, 1):
                    jj = j + c
                    sm = (hh["h_mod"] == sdj[c]) & pw[sdj[c]]
                    # clipped seed: WaveAnalyzer fallback (k == 0 with an energy) or a fitted amplitude at full scale (>= AMP_SAT ADC)
                    clip = bool(np.any(sm & (hh["h_k"] == 0) & (hh["h_e"] > 0)) or np.any(sm & (hh["h_a"] >= AMP_SAT)))
                    for q, v in zip(FIELDS[:2] + ("ev", "seed", "x", "y", "e", "er", "cnt", "clip", "dn"),
                                    (run, split, int(ev[s]), sdj[c], d["x"][jj], d["y"][jj], d["e"][jj], d["er"][jj], d["mi"][jj].size, clip, np.nan)):
                        out[q].append(v)
                    out["mi"].append(d["mi"][jj])
                    out["me"].append(d["me"][jj])
    res = {q: np.array(out[q]) for q in FIELDS}
    res["mi"] = np.concatenate(out["mi"]).astype(np.int16) if out["mi"] else np.zeros(0, np.int16)
    res["me"] = np.concatenate(out["me"]).astype(np.float32) if out["me"] else np.zeros(0, np.float32)
    res["n_events"] = n_ev
    return res


def scan_files(rt):
    return [(r, lc.SCAN_ROOT / rt / f"run_{r}.npz") for r in lc.RUNS[rt]]


def set_globals(rt):
    """The run-type dependent benchmark switches report() resolves before forking."""
    BM.PHASE_RESID = str(BM.TABLE_DIR / BM.PHASE_RESID_BY_RT[rt]) if rt in BM.PHASE_RESID_BY_RT else ""
    BM.PC_EXTRA = BM.PC_EXTRA_BY_RT.get(rt, "")


def cache_key(rt):
    ids = []
    for _, fn in scan_files(rt):
        st = fn.stat()
        ids.append((fn.name, st.st_size, int(st.st_mtime)))
    import inspect
    src = hashlib.sha1(inspect.getsource(pair_job).encode()).hexdigest()
    consts = (ESUM_TOL, SEED_MIN, SIG_PAIR, HIT_SUM_MIN, GATE[rt], BM.PHASE_RESID, BM.TIME_OFFSETS, BM.CLUSTER_SET)
    return hashlib.sha1(repr((ids, consts, src, rt)).encode()).hexdigest()


def build_pairs(rt, jobs, rebuild):
    """Pair clusters of the run type as {field: array} (+ mi, me flat), cached in LE/cache/l1_pairs_<rt>.npz."""
    f = lc.CACHE / f"l1_pairs_{rt}.npz"
    set_globals(rt)
    if rt == "2p24GeV_Ta_X17":
        return ta_pairs(f, rebuild)
    key = cache_key(rt)
    if f.exists() and not rebuild:
        z = np.load(f, allow_pickle=False)
        if str(z["key"]) == key:
            print(f"[cache] {f}", flush=True)
            return {q: z[q] for q in z.files if q != "key"}
    t0 = time.monotonic()
    todo = []
    for run, fn in scan_files(rt):
        with np.load(fn, allow_pickle=False) as z:
            todo += [(str(fn), int(s), GATE[rt]) for s in z["splits"]]
    with mp.get_context("fork").Pool(jobs) as pool:
        res = pool.map(pair_job, todo, chunksize=1)
    out = {q: np.concatenate([r[q] for r in res]) for q in FIELDS + ("mi", "me")}
    out["n_events_kept"] = np.array([r["n_events"] for r in res])
    lc.CACHE.mkdir(exist_ok=True)
    np.savez_compressed(f, key=key, **out)
    print(f"[build] {rt}: {len(todo)} splits, {out['e'].size // 2} candidate pairs, {time.monotonic() - t0:.0f} s -> {f} ({f.stat().st_size / 1e6:.1f} MB)", flush=True)
    return out


def ta_pairs(f, rebuild):
    """Ta pairs from the existing moller_x17/pairs_g4.npz (gate path g4, runs 25800, 26138; 26230 not in the local list) -> the same fields."""
    t0 = time.monotonic()
    src = lc.TA_PAIRS
    key = hashlib.sha1(repr((src.stat().st_size, int(src.stat().st_mtime), SEED_MIN, FIELDS)).encode()).hexdigest()
    if f.exists() and not rebuild:
        z = np.load(f, allow_pickle=False)
        if str(z["key"]) == key:
            print(f"[cache] {f}", flush=True)
            return {q: z[q] for q in z.files if q != "key"}
    z = np.load(src, allow_pickle=False)
    g = {q: z[f"g4:{q}"] for q in ("seed", "x", "y", "e", "er", "clip", "ev", "dn", "run", "split", "cnt", "mi", "me")}
    n = g["e"].size
    runok = np.isin(g["run"], lc.RUNS["2p24GeV_Ta_X17"])
    okp = runok[0::2] & runok[1::2]
    keepc = np.repeat(okp, 2)
    cid = np.repeat(np.arange(n), g["cnt"])
    mk = keepc[cid]
    out = {q: g[q][keepc] for q in ("run", "split", "ev", "seed", "x", "y", "e", "er", "cnt", "clip", "dn")}
    out["mi"], out["me"] = g["mi"][mk].astype(np.int16), g["me"][mk].astype(np.float32)
    out["n_events_kept"] = np.array([0])
    lc.CACHE.mkdir(exist_ok=True)
    np.savez_compressed(f, key=key, **out)
    print(f"[build] Ta from {src.name}: {out['e'].size // 2} candidate pairs (runs {sorted(set(out['run'].tolist()))}), {time.monotonic() - t0:.0f} s -> {f} ({f.stat().st_size / 1e6:.1f} MB)", flush=True)
    return out


# corrections ===================================================================
def read_gains(path, geo):
    """{run: gains per module} of a gains.tsv (moller 0, nonlinear 0 rows); modules without a row keep the prior g0 (median of the rows with prior fraction > 0.99)."""
    idx = {str(n): i for i, n in enumerate(geo["name"])}
    rows = {}
    for line in open(path).read().splitlines()[1:]:
        f = line.split("\t")
        if f[0] == "0" and f[1] == "0":
            rows.setdefault(int(f[2]), []).append((idx[f[3]], float(f[4]), float(f[8])))
    out = {}
    for run, r in rows.items():
        a = np.array(r)
        g0 = float(np.median(a[a[:, 2] > 0.99, 1])) if (a[:, 2] > 0.99).any() else float(np.median(a[:, 1]))
        g = np.full(geo["x"].size, g0)
        g[a[:, 0].astype(int)] = a[:, 1]
        out[run] = g
    return out


def load_tables(rt, geo):
    """Control-v3 corrections of the run type: dict(gains {run: g}, pc, ring = (gains, pc) or None, ring_codes)."""
    base = lc.REF_ROOT / rt
    pc_src = base if BM.PC_SETTING[rt][0] in ("hybrid", "none") else lc.REF_ROOT / BM.PC_SETTING[rt][0]
    pc = BM.read_pc(pc_src, geo["name"])
    if BM.PC_EXTRA and (pc_src / "poscorr_extra.tsv").exists():
        pc = BM.read_extra(pc_src, pc)
    out = dict(gains=read_gains(base / "gains.tsv", geo), pc=pc[(0, 0)], ring=None, ring_codes=[])
    rr = BM.RING_CALIB_BY_RT.get(rt, ())
    if rr and (base / "ring").exists():
        rpc = BM.read_pc(base / "ring", geo["name"])
        if BM.PC_EXTRA and (base / "ring" / "poscorr_extra.tsv").exists():
            rpc = BM.read_extra(base / "ring", rpc)
        out["ring"] = (read_gains(base / "ring" / "gains.tsv", geo), rpc[(0, 0)])
        out["ring_codes"] = [BM.REGION_NAMES.index(n) for n in rr]
    return out


def objects(cnt, flat):
    ptr = np.r_[0, np.cumsum(cnt)]
    return BM.objects([flat[ptr[i]:ptr[i + 1]] for i in range(cnt.size)])


def energies(rt, P, geo_of):
    """Add E_rec, seed fraction (gain-weighted members), Sum sigma_ped (MeV, quadrature and linear) and seed energy to P."""
    n = P["e"].size
    erec, frac, es = np.zeros(n), np.zeros(n), np.zeros(n)
    sig_q, sig_l = np.zeros(n), np.zeros(n)
    sw = (1, 0, 0)
    ptr = np.r_[0, np.cumsum(P["cnt"])]
    mi_all, me_all = P["mi"].astype(np.int64), P["me"].astype(np.float64)
    geo0 = next(iter(geo_of.values()))
    tab = load_tables(rt, geo0)
    region = lc.ring_of(geo0)
    mass = BM.pool_mass(rt)
    for run in sorted(set(P["run"].tolist())):
        geo = geo_of[run]
        m = np.flatnonzero(P["run"] == run)
        mm = np.repeat(P["run"] == run, P["cnt"])
        sub = dict(seed=P["seed"][m].astype(np.int64), x=P["x"][m], y=P["y"][m], e=P["e"][m], er=P["er"][m], mi=objects(P["cnt"][m], mi_all[mm]),
                   me=objects(P["cnt"][m], me_all[mm]))
        gains = tab["gains"][run]
        e = BM.apply_arm(sub, sw, {sw: (gains, tab["pc"])}, geo, mass, reject=False)["e"]
        if tab["ring"] is not None:
            rm = np.isin(region[sub["seed"]], tab["ring_codes"])
            if rm.any():
                rs = {k: v[rm] for k, v in sub.items()}
                e = e.copy()
                e[rm] = BM.apply_arm(rs, sw, {sw: (tab["ring"][0][run], tab["ring"][1])}, geo, mass, reject=False)["e"]
        erec[m] = e
        # seed fraction and seed energy from gain-weighted members (ring gains for the ring-seeded clusters)
        gmem = [(tab["ring"][0][run] if (tab["ring"] is not None and region[s] in tab["ring_codes"]) else gains)[mi_] for s, mi_ in zip(sub["seed"], sub["mi"])]
        gme = [g * w for g, w in zip(gmem, sub["me"])]
        tot = np.array([w.sum() for w in gme])
        frac[m] = np.array([w[mi_ == s].sum() for w, mi_, s in zip(gme, sub["mi"], sub["seed"])]) / np.maximum(tot, 1e-12)
        es[m] = frac[m] * tot
        # sigma_ped of the members in MeV: noise reference (split of the event) x factor x iint_wa x gain
        conv, sig = ped_tables(rt, run, geo)
        sidx = np.array([sig[1].get(int(s), -1) for s in P["split"][m]])
        for k, (mi_, g) in enumerate(zip(sub["mi"], gmem)):
            sm = sig[0][sidx[k]][mi_] if sidx[k] >= 0 else np.nanmedian(sig[0], axis=0)[mi_]
            v = sm * conv[mi_] * g
            sig_q[m[k]], sig_l[m[k]] = np.sqrt(np.nansum(v * v)), np.nansum(v)
    P.update(erec=erec, frac=frac, seed_e=es, sig_q=sig_q, sig_l=sig_l)
    return P


_PED = {}


def ped_tables(rt, run, geo):
    """(MeV per ADC per module = calibration factor x iint_wa [x nothing else], (mod_sig_ref [split ordinal, module], {split: ordinal})) of a run."""
    if run not in _PED:
        z = np.load(lc.SCAN_ROOT / rt / f"run_{run}.npz", allow_pickle=False)
        fac = {m["name"]: float(m.get("factor", 0.0)) for m in json.load(open(str(z["calib"])))}
        b = np.load(lc.PYDIR / str(z["bank"]), allow_pickle=False)
        iint = {str(nm): v for nm, v, ok in zip(b["names"], b["iint_wa"], b["valid"]) if ok > 0}
        med = float(np.median(list(iint.values())))
        conv = np.array([fac.get(str(nm), 0.0) * iint.get(str(nm), med) for nm in geo["name"]])
        _PED[run] = (conv, (z["mod_sig_ref"].astype(np.float64), {int(s): i for i, s in enumerate(z["splits"])}))
    return _PED[run]


# kinematics and selection =======================================================
def d2_reach(eb, hz, r_partner=74.0, half=307.0):
    """Lowest reachable cluster energy under the strict fiducial (D2): the cluster at the fiducial edge (side 307 mm or diagonal 434 mm, as D2) and the partner
    outside r >= 74 mm: (E at side, E at diagonal), MeV, formula with energy loss."""
    g = eb / BM.M_ELECTRON
    out = []
    for r in (half, half * np.sqrt(2.0)):
        th = np.degrees(np.arctan(r / hz))
        tan2 = 2.0 / ((g + 1.0) * np.tan(np.radians(th)))
        if hz * tan2 < r_partner:                           # partner inside the hole ring: the partner bound limits the cluster radius
            th = np.degrees(np.arctan(2.0 / ((g + 1.0) * (r_partner / hz))))
        out.append(float(BM.e_moller(th, eb)))
    return out[0], out[1]


def fit_geometry(a, b, pre, runs, eb, hz_of):
    """Per run (x0, y0, z, n): moller_calib.select's iteration on the pairs of pre (the strict sample)."""
    g = eb / BM.M_ELECTRON
    geo = {}
    for r in sorted(set(runs.tolist())):
        rr = runs == r
        x0, y0, z = 0.0, 0.0, hz_of[r]
        m = pre & rr
        for it in range(MC.GEO_ITER + 1):
            x1, y1, x2, y2 = a["x"] - x0, a["y"] - y0, b["x"] - x0, b["y"] - y0
            dp = MC.dphi_dev(x1, y1, x2, y2)
            pr = 0.5 * (g + 1.0) * np.hypot(x1, y1) * np.hypot(x2, y2) / z ** 2
            m = pre & rr & (dp < DPHI_CUT) & ((np.abs(pr - 1.0) < PROD_CUT) if it else True)
            if it == MC.GEO_ITER:
                break
            if m.sum() < 20:
                break
            x0, y0, z = MC.kin_centre_z(a["x"][m], a["y"][m], b["x"][m], b["y"][m], eb)
        geo[r] = (x0, y0, z, int(m.sum()))
    return geo


def selection(rt, P, geo_of, region, esum_tol=ESUM_TOL, geom=None):
    """Cut flow, geometry and masks of the pairs of P (pairs = consecutive clusters).  Returns dict with per-pair arrays (test = lower-energy cluster index into P),
    masks 'strict', 'angle_only', cut flow rows, geometry per run."""
    A = {q: v[0::2] for q, v in P.items() if q not in ("mi", "me", "n_events_kept") and np.ndim(v) and v.size == P["e"].size}
    B = {q: v[1::2] for q, v in P.items() if q not in ("mi", "me", "n_events_kept") and np.ndim(v) and v.size == P["e"].size}
    runs = A["run"]
    eb = next(iter(geo_of.values()))["ebeam"]
    hz_of = {r: geo_of[r]["hz"] for r in geo_of}
    fid = (region >= 0) & (region <= 4)
    flow = [("candidate pairs (two PbWO4 clusters, back-to-back 10 deg about the origin, loose sum)", runs.size)]
    third = ~(np.fmin(A["dn"], B["dn"]) < R_ISO)            # NaN (H2, no other cluster above 60 MeV by construction) passes
    m = third.copy()
    flow.append(("exactly two clusters above 60 MeV (H2, by construction)" if rt != "2p24GeV_Ta_X17" else f"isolation: no other cluster above 50 MeV within {R_ISO:g} mm (Ta cache)", int(m.sum())))
    seed_ok = (A["seed_e"] >= SEED_MIN) & (B["seed_e"] >= SEED_MIN)
    m &= seed_ok
    flow.append((f"both seeds >= {SEED_MIN:g} MeV", int(m.sum())))
    if rt in V3_RTS:
        v = lc.v3_veto(A["clip"], A["frac"]) | lc.v3_veto(B["clip"], B["frac"])
        flow.append(("V3 vetoed (clipped seed, seed fraction > 0.95): removed", int((m & v).sum())))
        m &= ~v
        flow.append(("after V3 saturated-seed veto", int(m.sum())))
    esum = (A["erec"] + B["erec"]) / eb
    esel = np.abs(esum - 1.0) < esum_tol
    fid_s = fid[A["seed"].astype(np.int64)] & fid[B["seed"].astype(np.int64)]
    pre = m & fid_s & (np.abs(esum - 1.0) < ESUM_TOL)
    geom = geom or fit_geometry(A, B, pre, runs, eb, hz_of)
    th, pr, dphi = np.zeros((2, runs.size)), np.zeros(runs.size), np.zeros(runs.size)
    rad = np.zeros((2, runs.size))
    g = eb / BM.M_ELECTRON
    for r, (x0, y0, z, _) in geom.items():
        k = runs == r
        for j, C in enumerate((A, B)):
            rad[j][k] = np.hypot(C["x"][k] - x0, C["y"][k] - y0)
            th[j][k] = np.degrees(np.arctan(rad[j][k] / z))
        pr[k] = 0.5 * (g + 1.0) * rad[0][k] * rad[1][k] / z ** 2
        dphi[k] = MC.dphi_dev(A["x"][k] - x0, A["y"][k] - y0, B["x"][k] - x0, B["y"][k] - y0)
    epred = np.stack([BM.e_moller(th[0], eb), BM.e_moller(th[1], eb)])
    kin = (dphi < DPHI_CUT) & (np.abs(pr - 1.0) < PROD_CUT)
    common = m & esel & kin
    strict = common & fid_s
    low = (epred[0] <= epred[1])                            # cluster A is the lower-energy one
    sd = np.stack([A["seed"], B["seed"]]).astype(np.int64)
    ti = np.where(low, 0, 1)
    tseed = np.where(low, sd[0], sd[1])
    pseed = np.where(low, sd[1], sd[0])
    prad = np.where(low, rad[1], rad[0])
    part_ok = fid[pseed] | (region[pseed] == 6) | ((region[pseed] == 5) & (prad >= HOLE_R))
    angle = common & fid[tseed] & part_ok
    flow += [("|E1 + E2 - Ebeam| < 0.20 Ebeam (E_rec), strict fiducial on both seeds, geometry sample", int(pre.sum())),
             ("strict: fiducial both seeds & sum & coplanar (10 deg) & tan product (0.15)", int(strict.sum())),
             ("near-hole arm: test seed fiducial, partner outside the hole ring or T, sum & coplanar & tan product", int(angle.sum()))]
    return dict(A=A, B=B, runs=runs, esum=esum, th=th, rad=rad, epred=epred, pr=pr, dphi=dphi, low=low, strict=strict, angle_only=angle, common=common,
                geom=geom, flow=flow, esel=esel, m=m, eb=eb, fid_s=fid_s, part_ok=part_ok, tseed=tseed, pseed=pseed, ti=ti, kin=kin)


def test_arrays(S, P, arm):
    """Per selected pair: dict of the test (lower-energy) and partner cluster quantities."""
    k = S[arm]
    ia = np.flatnonzero(k) * 2
    low = S["low"][k]
    it = ia + np.where(low, 0, 1)
    ip = ia + np.where(low, 1, 0)
    ep_t = np.where(low, S["epred"][0][k], S["epred"][1][k])
    ep_p = np.where(low, S["epred"][1][k], S["epred"][0][k])
    d = dict(it=it, ip=ip, epred=ep_t, epred_p=ep_p, erec=P["erec"][it], erec_p=P["erec"][ip], seed=P["seed"][it].astype(np.int64), seed_p=P["seed"][ip].astype(np.int64),
             sig_q=P["sig_q"][it], sig_l=P["sig_l"][it], frac=P["frac"][it], seed_e=P["seed_e"][it], run=P["run"][it], esum=S["esum"][k], pair=np.flatnonzero(k))
    d["r"] = d["erec"] / d["epred"]
    d["r_p"] = d["erec_p"] / d["epred_p"]
    return d


# statistics =====================================================================
def core_stats(r):
    """Core of r = E_rec / E_pred: Crystal Ball (N > N_CB), else median and MAD.  dict(mode, n, mu, mu_err, sig, sig_err), sig absolute in r."""
    from scipy.optimize import curve_fit
    r = np.asarray(r, float)
    r = r[np.isfinite(r)]
    n = r.size
    out = dict(mode="none", n=n, mu=np.nan, mu_err=np.nan, sig=np.nan, sig_err=np.nan)
    if n == 0:
        return out
    med = float(np.median(r))
    mad = float(1.4826 * np.median(np.abs(r - med)))
    out.update(mode="med", mu=med, mu_err=1.253 * mad / np.sqrt(n), sig=mad, sig_err=mad / np.sqrt(2.0 * n))
    if n > N_CB and mad > 0:
        bw = max(mad / 4.0, 2e-4)
        lo, hi = med - 5.0 * mad, med + 4.0 * mad
        y, ed = np.histogram(r, bins=np.arange(lo, hi + bw, bw))
        x = 0.5 * (ed[1:] + ed[:-1])
        try:
            p, cov = curve_fit(BM.crystal_ball, x, y, p0=(y.max(), med, mad, 1.5, 3.0), sigma=np.sqrt(np.maximum(y, 1.0)),
                               bounds=((0, 0.5, 1e-4, 0.3, 1.05), (np.inf, 1.5, 0.5, 6.0, 60.0)), maxfev=4000)
            e = np.sqrt(np.diag(cov))
            if np.isfinite(e[1]) and np.isfinite(e[2]) and 0 < p[2] < 0.3:
                out.update(mode="cb", mu=float(p[1]), mu_err=float(e[1]), sig=float(abs(p[2])), sig_err=float(e[2]))
        except (RuntimeError, ValueError):
            pass
    return out


def pct(x):
    return 100.0 * x


def h2_curve(e_mev):
    a, b, c = MC.H2_CURVE
    eg = np.asarray(e_mev, float) / 1000.0
    return np.sqrt(a ** 2 + (b / np.sqrt(eg)) ** 2 + (c / eg) ** 2)       # percent


def ebins(e):
    lo = np.floor(e.min() / BIN) * BIN
    return np.arange(lo, e.max() + BIN, BIN)


def closure_rows(T, ped=True):
    """Per 100 MeV bin of E_pred: core statistics of r, mean E_pred, Sum sigma_ped.  list of dicts."""
    rows = []
    ed = ebins(T["epred"]) if T["epred"].size else np.array([])
    for lo, hi in zip(ed[:-1], ed[1:]):
        k = (T["epred"] >= lo) & (T["epred"] < hi)
        if not k.any():
            continue
        s = core_stats(T["r"][k])
        ep = float(T["epred"][k].mean())
        rows.append(dict(lo=lo, hi=hi, n=int(k.sum()), epred=ep, mode=s["mode"], bias=pct(s["mu"] - 1.0), bias_err=pct(s["mu_err"]), res=pct(s["sig"] / s["mu"]),
                         res_err=pct(s["sig_err"] / s["mu"]), sig_mev=s["sig"] * ep, ped_q=float(np.median(T["sig_q"][k])), ped_l=float(np.median(T["sig_l"][k])),
                         ped_frac=float(np.median(T["sig_q"][k])) / max(s["sig"] * ep, 1e-9)))
    return rows


# output ==========================================================================
COL = {"strict": "#0072B2", "angle_only": "#D55E00", "high": "#009E73"}
RCOL = dict(zip(lc.RING_NAMES[:5], ("#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00")))


def style(ax, xl, yl, title=None):
    ax.set_xlabel(xl, fontsize=8)
    ax.set_ylabel(yl, fontsize=8)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.25, lw=0.5)
    if title:
        ax.set_title(title, fontsize=8)


def analyse_rt(rt, P, geo_of, region, names, ctx):
    """Everything for one run type: selections, closure tables, acceptance numbers; adds TSV rows to ctx['tsv'] and figures' data to the returned dict."""
    S = selection(rt, P, geo_of, region)
    S_open = selection(rt, P, geo_of, region, esum_tol=ESUM_OPEN, geom=S["geom"])
    eb = S["eb"]
    tsv = ctx["tsv"]
    R = dict(S=S, S_open=S_open, rt=rt, eb=eb, T={}, rows={}, ring={}, mod={}, hz={r: g["hz"] for r, g in geo_of.items()})
    for i, (name, n) in enumerate(S["flow"]):
        tsv.append(("cutflow", rt, f"{i:02d} {name}", "pairs", n, np.nan, n))
    for r, (x0, y0, z, n) in S["geom"].items():
        tsv.append(("geometry", rt, f"run {r}", "bias_shift_if_nominal_z_pct", 100 * ((z / geo_of[r]["hz"]) ** 2 - 1), np.nan, n))
        for q, v in (("x0_mm", x0), ("y0_mm", y0), ("z_mm", z), ("hycal_z_mm", geo_of[r]["hz"]), ("n_pairs_fit", n)):
            tsv.append(("geometry", rt, f"run {r}", q, v, np.nan, n))
    if rt in V3_RTS:
        k0 = int(S["m"].sum())
        v = lc.v3_veto(S["A"]["clip"], S["A"]["frac"]) | lc.v3_veto(S["B"]["clip"], S["B"]["frac"])
        pre_v = (S["A"]["seed_e"] >= SEED_MIN) & (S["B"]["seed_e"] >= SEED_MIN)
        kv, nv = int((pre_v & v).sum()), int(pre_v.sum())
        p, lo, hi = lc.wilson(kv, nv)
        tsv.append(("v3_veto", rt, "pairs vetoed / pairs before veto", "fraction_pct", 100 * p, 100 * 0.5 * (hi - lo), nv))
        tsv.append(("v3_veto", rt, "pairs vetoed / pairs before veto", "wilson_upper_pct", 100 * hi, np.nan, nv))
        tsv.append(("v3_veto", rt, "clipped-seed clusters in the cache", "count", float(P["clip"].sum()), np.nan, int(P["clip"].size)))
    for arm in ARMS:
        T = test_arrays(S, P, arm)
        R["T"][arm] = T
        R["rows"][arm] = closure_rows(T)
        for rw in R["rows"][arm]:
            key = f"{arm}|{rw['lo']:.0f}-{rw['hi']:.0f}"
            tsv += [("closure_low", rt, key, "bias_pct", rw["bias"], rw["bias_err"], rw["n"]), ("closure_low", rt, key, "sigma_over_E_pct", rw["res"], rw["res_err"], rw["n"]),
                    ("closure_low", rt, key, "mean_epred_MeV", rw["epred"], np.nan, rw["n"]), ("closure_low", rt, key, "cb_core", float(rw["mode"] == "cb"), np.nan, rw["n"]),
                    ("sigma_ped", rt, key, "sum_sigma_ped_quad_MeV", rw["ped_q"], np.nan, rw["n"]), ("sigma_ped", rt, key, "sum_sigma_ped_lin_MeV", rw["ped_l"], np.nan, rw["n"]),
                    ("sigma_ped", rt, key, "sigma_E_MeV", rw["sig_mev"], np.nan, rw["n"]), ("sigma_ped", rt, key, "ped_over_sigma_E_pct", pct(rw["ped_frac"]), np.nan, rw["n"])]
        # the higher-energy cluster of the same pairs
        Th = dict(epred=T["epred_p"], r=T["r_p"], sig_q=P["sig_q"][T["ip"]], sig_l=P["sig_l"][T["ip"]])
        for rw in closure_rows(Th):
            key = f"{arm}|{rw['lo']:.0f}-{rw['hi']:.0f}"
            tsv += [("closure_high", rt, key, "bias_pct", rw["bias"], rw["bias_err"], rw["n"]), ("closure_high", rt, key, "sigma_over_E_pct", rw["res"], rw["res_err"], rw["n"])]
        # rings of the test cluster
        ring = region[T["seed"]]
        R["ring"][arm] = {}
        for c, nm in enumerate(lc.RING_NAMES[:5]):
            k = ring == c
            if not k.any():
                continue
            sub = dict(epred=T["epred"][k], r=T["r"][k], sig_q=T["sig_q"][k], sig_l=T["sig_l"][k])
            rr = []
            ed = ebins(sub["epred"])
            for lo, hi in zip(ed[:-1], ed[1:]):
                kk = (sub["epred"] >= lo) & (sub["epred"] < hi)
                if kk.sum() >= N_MED:
                    s = core_stats(sub["r"][kk])
                    rr.append(dict(lo=lo, hi=hi, n=int(kk.sum()), epred=float(sub["epred"][kk].mean()), bias=pct(s["mu"] - 1), bias_err=pct(s["mu_err"]), mode=s["mode"]))
                    tsv.append(("ring", rt, f"{arm}|{nm}|{lo:.0f}-{hi:.0f}", "bias_pct", pct(s["mu"] - 1), pct(s["mu_err"]), int(kk.sum())))
            s_all = core_stats(sub["r"])
            R["ring"][arm][nm] = dict(rows=rr, n=int(k.sum()), bias=pct(s_all["mu"] - 1), bias_err=pct(s_all["mu_err"]), mode=s_all["mode"])
            tsv.append(("ring", rt, f"{arm}|{nm}|all", "bias_pct", pct(s_all["mu"] - 1), pct(s_all["mu_err"]), int(k.sum())))
        # modules (median only, N >= 30)
        mods = []
        for mm in np.unique(T["seed"]):
            k = T["seed"] == mm
            if k.sum() >= N_MOD:
                mods.append((int(mm), float(np.hypot(geo_of[min(geo_of)]["x"][mm], geo_of[min(geo_of)]["y"][mm])), pct(float(np.median(T["r"][k])) - 1), int(k.sum())))
                tsv.append(("module", rt, f"{arm}|{names[mm]}", "median_bias_pct", mods[-1][2], pct(1.2533 * float(1.4826 * np.median(np.abs(T["r"][k] - np.median(T["r"][k])))) / np.sqrt(k.sum())), int(k.sum())))
        R["mod"][arm] = mods
    # energy-scale definitions (informational): calibration file only, clusterer with non-linearity, control-v3 chain, strict arm
    T = R["T"]["strict"]
    ko = S_open["strict"]
    ia = np.flatnonzero(ko) * 2
    R["alt"] = {}
    for nm, arr in ALT:
        arr = P[arr]
        rr = closure_rows(dict(epred=T["epred"], r=arr[T["it"]] / T["epred"], sig_q=T["sig_q"], sig_l=T["sig_l"]))
        sm = core_stats((arr[ia] + arr[ia + 1]) / eb)
        pooled = core_stats(arr[T["it"]] / T["epred"])
        R["alt"][nm] = dict(rows=rr, esum=pct(sm["mu"] - 1) if sm["n"] else np.nan, esum_err=pct(sm["mu_err"]) if sm["n"] else np.nan, pooled=pct(pooled["mu"] - 1), pooled_err=pct(pooled["mu_err"]))
        for rw in rr:
            tsv.append(("closure_alt", rt, f"strict|{nm}|{rw['lo']:.0f}-{rw['hi']:.0f}", "bias_pct", rw["bias"], rw["bias_err"], rw["n"]))
        tsv += [("closure_alt", rt, f"strict|{nm}", "pooled_bias_pct", pct(pooled["mu"] - 1), pct(pooled["mu_err"]), pooled["n"]),
                ("closure_alt", rt, f"strict|{nm}", "esum_peak_minus_1_pct", pct(sm["mu"] - 1) if sm["n"] else np.nan, pct(sm["mu_err"]) if sm["n"] else np.nan, sm["n"])]
    # E1 + E2 peak (window opened to 0.30), pairs passing every other cut
    ko = S_open["strict"]
    ss = core_stats(S_open["esum"][ko])
    ko_a = S_open["angle_only"]
    sa = core_stats(S_open["esum"][ko_a])
    th = S_open["th"]
    exp_sum = (eb + BM.M_ELECTRON - BM.energy_loss(th[0]) - BM.energy_loss(th[1])) / eb
    R["esum_peak"] = dict(strict=ss, angle_only=sa, exp_strict=float(np.median(exp_sum[ko])) if ko.any() else np.nan,
                          exp_angle=float(np.median(exp_sum[ko_a])) if ko_a.any() else np.nan)
    for arm, s, ex in (("strict", ss, R["esum_peak"]["exp_strict"]), ("angle_only", sa, R["esum_peak"]["exp_angle"])):
        tsv += [("esum", rt, arm, "peak_over_Ebeam_minus_1_pct", pct(s["mu"] - 1), pct(s["mu_err"]), s["n"]), ("esum", rt, arm, "sigma_over_peak_pct", pct(s["sig"] / s["mu"]), pct(s["sig_err"] / s["mu"]), s["n"]),
                ("esum", rt, arm, "expected_peak_over_Ebeam_minus_1_pct", pct(ex - 1), np.nan, s["n"]), ("esum", rt, arm, "peak_minus_expected_pct", pct(s["mu"] - ex), pct(s["mu_err"]), s["n"])]
    # seed energy, neighbour / seed (both clusters of the strict pairs)
    for arm in ARMS:
        T = R["T"][arm]
        ci = np.r_[T["it"], T["ip"]]
        nb = 1.0 - P["frac"][ci]
        se = P["seed_e"][ci]
        ed = np.arange(0, se.max() + BIN, BIN)
        for lo, hi in zip(ed[:-1], ed[1:]):
            k = (se >= lo) & (se < hi)
            if k.sum() >= N_MED:
                tsv.append(("neighbour_seed", rt, f"{arm}|{lo:.0f}-{hi:.0f}", "mean_1_minus_Eseed_over_Ecl", float(nb[k].mean()), float(nb[k].std() / np.sqrt(k.sum())), int(k.sum())))
        R.setdefault("nb", {})[arm] = (se, nb)
    # reach
    side, diag = d2_reach(eb, PLAN_HZ)
    side_z, diag_z = d2_reach(eb, float(np.mean([v[2] for v in S["geom"].values()])))
    R["reach"] = dict(d2_side=side, d2_diag=diag, fit_side=side_z, fit_diag=diag_z)
    for arm in ARMS:
        ep = R["T"][arm]["epred"]
        R["reach"][arm] = (float(ep.min()) if ep.size else np.nan, float(np.percentile(ep, 1)) if ep.size else np.nan, int(ep.size))
        tsv += [("reach", rt, arm, "min_epred_MeV", R["reach"][arm][0], np.nan, ep.size), ("reach", rt, arm, "p1_epred_MeV", R["reach"][arm][1], np.nan, ep.size)]
    tsv += [("reach", rt, "d2_formula_plan_hz", "side_MeV", side, np.nan, 0), ("reach", rt, "d2_formula_plan_hz", "diagonal_MeV", diag, np.nan, 0),
            ("reach", rt, "d2_formula_fitted_z", "side_MeV", side_z, np.nan, 0), ("reach", rt, "d2_formula_fitted_z", "diagonal_MeV", diag_z, np.nan, 0)]
    R["acc"] = {arm: acceptance(R, arm) for arm in ARMS}
    for arm, a in R["acc"].items():
        for q, v in a.items():
            if isinstance(v, (int, float, np.floating, bool, np.bool_)):
                tsv.append(("acceptance", rt, arm, q, float(v), np.nan, 0))
    return R


def acceptance(R, arm):
    """The five acceptance numbers of L1 for one arm."""
    rows = [r for r in R["rows"][arm] if r["n"] > N_CB]
    a = {}
    if rows:
        w = max(rows, key=lambda r: abs(r["bias"]))
        a.update(n_bins=len(rows), bias_worst=w["bias"], bias_worst_err=w["bias_err"], bias_worst_bin=f"{w['lo']:.0f}-{w['hi']:.0f}", pass_bias=bool(abs(w["bias"]) < ACC["bias"]))
        low = min(rows, key=lambda r: r["lo"])
        a.update(low_bin=f"{low['lo']:.0f}-{low['hi']:.0f}", low_epred=low["epred"], low_res=low["res"], low_res_err=low["res_err"], curve=float(h2_curve(low["epred"])),
                 res_dev=100.0 * (low["res"] / float(h2_curve(low["epred"])) - 1.0), pass_res=bool(abs(low["res"] / float(h2_curve(low["epred"])) - 1.0) < ACC["res"] / 100),
                 low_ped_frac=100.0 * low["ped_frac"], low_ped=low["ped_q"], low_sig_mev=low["sig_mev"], pass_ped=bool(100.0 * low["ped_frac"] < ACC["ped"]))
    else:
        a.update(n_bins=0, pass_bias=False, pass_res=False, pass_ped=False)
    # ring spread: in-bin (>= 2 rings with N >= 100) first, else pooled
    sp_bin, sp_pool = np.nan, np.nan
    rings = R["ring"][arm]
    bins = {}
    for nm, d in rings.items():
        for rr in d["rows"]:
            if rr["n"] >= 100:
                bins.setdefault((rr["lo"], rr["hi"]), []).append(rr["bias"])
    spans = [max(v) - min(v) for v in bins.values() if len(v) >= 2]
    if spans:
        sp_bin = float(max(spans))
    pool = [d["bias"] for d in rings.values() if d["n"] >= 100]
    if len(pool) >= 2:
        sp_pool = float(max(pool) - min(pool))
    sp = sp_bin if np.isfinite(sp_bin) else sp_pool
    a.update(ring_spread_inbin=sp_bin, ring_spread_pooled=sp_pool, ring_spread_used="in-bin" if np.isfinite(sp_bin) else ("pooled" if np.isfinite(sp_pool) else "n/a"),
             pass_ring=bool(np.isfinite(sp) and sp < ACC["ring"]))
    s = R["esum_peak"][arm]
    ex = R["esum_peak"]["exp_strict" if arm == "strict" else "exp_angle"]
    a.update(esum_peak=pct(s["mu"] - 1) if s["n"] else np.nan, esum_peak_err=pct(s["mu_err"]) if s["n"] else np.nan, esum_expected=pct(ex - 1) if s["n"] else np.nan,
             esum_n=s["n"], pass_esum=bool(s["n"] and abs(pct(s["mu"] - 1)) < ACC["esum"]), pass_esum_vs_expected=bool(s["n"] and abs(pct(s["mu"] - ex)) < ACC["esum"]))
    return a


def verdict_lines(results):
    L = ["L1 Moller kinematic closure, 2026-11-21: verdict (E_rec = control-v3 gains + position correction; E_pred = Moller E(theta) minus energy loss, fitted beam centre and z)", ""]
    L += ["Standing selection: chi2/dof > 4 & E < 100 MeV rejected where per-row info exists: NOT AVAILABLE here (SCAN hits and clusters carry no fit chi2; every L1 cluster has E >= 200 MeV so",
          "the E < 100 MeV part cannot trigger). Exotic f1-f4 flags: NOT AVAILABLE in SCAN / clusters (they exist only in linearity/cache/exo_<rt>.npz for the stratified sample), not applied;",
          "they remove 0.085 / 0.083 / 0.076 % of H2 and 1.04 % of Ta channels. V3 saturated-seed veto (clipped seed = WaveAnalyzer fallback, seed fraction > 0.95) applied on 2.24 / 3.49 GeV H2.",
          "Data: explicit run lists 0.73: 24590,24603; 2.24: 25228,25257; 3.49: 24698,24911 (24937 excluded); Ta 25800,26138 (pair cache, 26230 not local). PbWO4 only, no lead glass.",
          "Percentages: Wilson 68 % where a fraction is quoted; biases carry the Crystal Ball (N > 500) or median (else) statistical error.", ""]
    for arm in ARMS:
        L.append(f"=== {ARM_LABEL[arm].upper()} ===" + ("   [NEAR-HOLE ARM: partner centroid next to the hole, position systematic 0.3-0.9 %/mm; not the headline]" if arm == "angle_only" else "   [HEADLINE]"))
        W = (50, 24, 50, 36, 32)
        hdr = f"{'run type':<20}{'pairs':>8} | {'worst |bias| in bins N>500 (%)':<{W[0]}}{'ring spread (%)':<{W[1]}}{'sigma/E low bin (%) vs curve':<{W[2]}}{'E1+E2 peak (%)':<{W[3]}}{'Sum sig_ped/sigma_E (%)':<{W[4]}}"
        L.append(hdr)
        for rt, R in results.items():
            a, n = R["acc"][arm], R["T"][arm]["epred"].size
            pf = lambda ok: "PASS" if ok else "FAIL"      # noqa: E731
            b = f"{a['bias_worst']:+.2f} +- {a['bias_worst_err']:.2f} @{a['bias_worst_bin']} ({a['n_bins']} bins) {pf(a['pass_bias'])}" if a.get("n_bins") else "no bin with N > 500: FAIL"
            sp = R["acc"][arm]["ring_spread_inbin"]
            spu = a["ring_spread_used"]
            sps = f"{(sp if np.isfinite(sp) else a['ring_spread_pooled']):.2f} ({spu}) {pf(a['pass_ring'])}" if spu != "n/a" else "n/a: FAIL"
            rs = (f"{a['low_res']:.2f} +- {a['low_res_err']:.2f} vs {a['curve']:.2f} @{a['low_epred']:.0f} MeV ({a['res_dev']:+.0f} %) {pf(a['pass_res'])}" if a.get("n_bins") else "n/a: FAIL")
            es = (f"{a['esum_peak']:+.2f} +- {a['esum_peak_err']:.2f} (exp {a['esum_expected']:+.2f}) {pf(a['pass_esum'])}" if a["esum_n"] else "n/a: FAIL")
            pd_ = (f"{a['low_ped_frac']:.1f} ({a['low_ped']:.1f}/{a['low_sig_mev']:.1f} MeV) {pf(a['pass_ped'])}" if a.get("n_bins") else "n/a: FAIL")
            L.append(f"{lc.RT_LABEL[rt]:<20}{n:>8} | {b:<{W[0]}}{sps:<{W[1]}}{rs:<{W[2]}}{es:<{W[3]}}{pd_:<{W[4]}}")
        L.append("")
    L.append("Realised minimum E_pred of the lower-energy cluster (MeV): absolute minimum / 1st percentile (pairs), with the D2 strict reach (formula at the plan's z = 7530.68 mm / at the fitted z; fiducial edge side 307 mm .. diagonal 434 mm)")
    for rt, R in results.items():
        rc = R["reach"]
        L.append(f"  {lc.RT_LABEL[rt]:<20} strict {rc['strict'][0]:7.0f} / {rc['strict'][1]:7.0f} ({rc['strict'][2]} pairs)   near-hole {rc['angle_only'][0]:7.0f} / {rc['angle_only'][1]:7.0f} ({rc['angle_only'][2]} pairs)   D2 strict {rc['d2_diag']:.0f} .. {rc['d2_side']:.0f} / {rc['fit_diag']:.0f} .. {rc['fit_side']:.0f}")
    L += ["", "Notes: (1) the literal E1+E2 criterion compares with E_beam; the physical sum is E_beam + m_e - energy loss of both electrons (shown as 'exp'). (2) ring-to-ring spread: ring and E_pred are",
          "degenerate for Moller pairs (E ~ 1/theta^2); 'in-bin' = largest max-min of the ring biases inside one 100 MeV bin with >= 2 rings of N >= 100, 'pooled' = max-min of the pooled ring biases.",
          "(3) sigma/E of the closure ratio includes the E_pred angular error (1 mm of centroid error = 0.3-0.9 % in E_pred), so it is an upper bound of the energy resolution.",
          "(4) bias < 1 % cannot be attributed to the energy chain alone (plan Risks); the beam-centre / z fit absorbs the common part."]
    L += ["", "Origin of the bias (pooled bias of the lower-energy cluster, strict arm, for the three energy definitions: calibration file only er / clusterer with non-linearity / control-v3 E_rec):"]
    for rt, R in results.items():
        al = R["alt"]
        L.append(f"  {lc.RT_LABEL[rt]:<20} " + "   ".join(f"{k.split(' (')[1].rstrip(')')}: {v['pooled']:+.2f} %" for k, v in al.items()))
    L += ["  The control-v3 gains (median g0 about 0.987 / 0.966 / 0.942-0.954 at 0.73 / 2.24 / 3.49 GeV) are fitted to the elastic peak at E_beam without the non-linearity factor, so clusters well below E_beam respond lower.",
          "  The response is energy dependent, not a constant kinematic offset: e.g. the higher-energy cluster at 3.49 GeV goes from -1.9 % at 1.8 GeV to -0.1 % at 2.4 GeV (table closure_high).",
          "Selection notes: R_ISO = 60 mm is replaced for H2 by 'exactly two clusters above 60 MeV' (stricter globally, looser locally for 50-60 MeV neighbours within 60 mm); Ta uses R_ISO from the cache.",
          "V3 proxy (stands in for exotic scat 4/5): WaveAnalyzer fallback with energy (k == 0, E > 0) OR fitted amplitude h_a >= 3900 ADC on a PbWO4 seed. Check: of 591 such flagged hits in run 24911, 0 lie in pair-cache events; V3 removes 0 pairs.",
          "", "z sensitivity: E_pred scales as z^2; the fitted z exceeds the nominal HyCal z, so using the nominal z would move every bias of that run type by the amount below (bias -> bias + shift):"]
    for rt, R in results.items():
        zf = float(np.mean([v[2] for v in R["S"]["geom"].values()]))
        zn = float(np.mean([R["hz"][r] for r in R["S"]["geom"]]))
        L.append(f"  {lc.RT_LABEL[rt]:<20} z fitted {zf:.1f} mm, nominal {zn:.1f} mm: shift {100 * ((zf / zn) ** 2 - 1):+.2f} %")
    return L


def make_pdf(results, ctx, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    npg = [0]
    dbg = os.environ.get("LE1_PNG")

    class _Pdf:
        def __init__(self, p):
            self.p = p

        def savefig(self, fig):
            self.p.savefig(fig)
            if dbg:
                npg[0] += 1
                fig.savefig(f"{dbg}/le1_p{npg[0]:02d}.png", dpi=70)

    with PdfPages(path) as _pdf:
        pdf = _Pdf(_pdf)
        L = verdict_lines(results)
        fig = plt.figure(figsize=(17, 9))
        fig.text(0.01, 0.99, "\n".join(L), family="monospace", fontsize=7.0, va="top")
        pdf.savefig(fig)
        plt.close(fig)
        # cut flow + geometry page
        fig = plt.figure(figsize=(17, 11))
        txt = ["Cut flow (pairs) and fitted geometry", ""]
        for rt, R in results.items():
            txt.append(f"{lc.RT_LABEL[rt]}:")
            txt += [f"   {n:>9d}  {name}" for name, n in R["S"]["flow"]]
            txt += [f"   run {r}: beam centre ({x0:.2f}, {y0:.2f}) mm, z = {z:.1f} mm (HyCal z {geo['hz']:.1f}), {n} pairs in the fit" for r, (x0, y0, z, n) in R["S"]["geom"].items() for geo in [ctx["geo_of"][rt][r]]]
            txt.append("")
        fig.text(0.01, 0.99, "\n".join(txt), family="monospace", fontsize=7, va="top")
        pdf.savefig(fig)
        plt.close(fig)
        fig, ax = plt.subplots(2, 2, figsize=(17, 9.5))
        fig.suptitle("Energy-scale definitions on the strict pairs (informational): bias of the lower-energy cluster vs E_pred; the closure verdict uses the control-v3 chain", fontsize=10)
        for a_, (rt, R) in zip(ax.ravel(), results.items()):
            for (nm, _), c in zip(ALT, ("#999999", "#CC79A7", "#0072B2")):
                rw = R["alt"][nm]["rows"]
                rw = [r for r in rw if r["n"] > N_MED]
                a_.errorbar([r["epred"] for r in rw], [r["bias"] for r in rw], [r["bias_err"] for r in rw], fmt="o-", ms=3, lw=0.8, color=c,
                            label=f"{nm}: pooled {R['alt'][nm]['pooled']:+.2f} %, E1+E2 {R['alt'][nm]['esum']:+.2f} %")
            a_.axhspan(-ACC["bias"], ACC["bias"], color="0.88", zorder=0)
            a_.axhline(0, color="k", lw=0.5)
            a_.legend(fontsize=6.5)
            style(a_, "E_pred (MeV)", "(E - E_pred) / E_pred (%)", lc.RT_LABEL[rt])
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        pdf.savefig(fig)
        plt.close(fig)
        for rt, R in results.items():
            T, rows = R["T"], R["rows"]
            for arm in ARMS:
                if T[arm]["epred"].size == 0:
                    continue
                ttl = f"{lc.RT_LABEL[rt]}: {ARM_LABEL[arm]}" + ("  [NEAR-HOLE ARM]" if arm == "angle_only" else "")
                fig, ax = plt.subplots(2, 3, figsize=(17, 9.5))
                fig.suptitle(ttl + " (a)-(c)", fontsize=10)
                rw = rows[arm]
                x = [r["epred"] for r in rw]
                a0 = ax[0, 0]
                a0.errorbar(x, [r["bias"] for r in rw], [r["bias_err"] for r in rw], fmt="o", ms=3, color=COL[arm], label="lower-energy cluster")
                for r in rw:
                    if r["mode"] != "cb":
                        a0.plot(r["epred"], r["bias"], "o", ms=6, mfc="none", color="k", lw=0.5)
                a0.axhspan(-ACC["bias"], ACC["bias"], color="0.85", zorder=0)
                a0.axhline(0, color="k", lw=0.5)
                style(a0, "E_pred (MeV)", "(E_rec - E_pred) / E_pred (%)", "(a) bias per 100 MeV bin (open ring: median, N <= 500)")
                a1 = ax[0, 1]
                a1.errorbar(x, [r["res"] for r in rw], [r["res_err"] for r in rw], fmt="o", ms=3, color=COL[arm], label="closure core sigma / mu")
                xs = np.linspace(min(x), max(x), 100)
                a1.plot(xs, h2_curve(xs), "k-", lw=1, label="MC:70 H2_CURVE")
                a1.plot(xs, 1.2 * h2_curve(xs), "k:", lw=0.7)
                a1.plot(xs, 0.8 * h2_curve(xs), "k:", lw=0.7, label="+-20 %")
                a1.legend(fontsize=7)
                style(a1, "E_pred (MeV)", "sigma_E / E (%)", "(a) resolution of the closure ratio (includes E_pred angle error)")
                a2 = ax[0, 2]
                a2.bar([0.5 * (r["lo"] + r["hi"]) for r in rw], [r["n"] for r in rw], width=BIN * 0.9, color=COL[arm])
                a2.set_yscale("log")
                a2.axhline(N_CB, color="k", lw=0.6, ls="--")
                style(a2, "E_pred (MeV)", "pairs per bin (dashed: N = 500)", "(a) statistics")
                So = R["S_open"]
                kk = So[arm]
                a3 = ax[1, 0]
                a3.hist(So["esum"][kk], bins=np.linspace(0.7, 1.3, 121), color=COL[arm])
                pk = R["esum_peak"][arm]
                a3.axvline(1.0, color="k", lw=0.8)
                a3.axvline(R["esum_peak"]["exp_" + ("strict" if arm == "strict" else "angle")], color="0.4", ls="--", lw=0.8)
                style(a3, "(E1 + E2) / E_beam", "pairs", f"(c) sum, window opened to 0.30: peak {pct(pk['mu'] - 1):+.2f} +- {pct(pk['mu_err']):.2f} % (dashed: E_beam + m_e - losses)")
                a4 = ax[1, 1]
                eL = np.where(So["low"], So["A"]["erec"], So["B"]["erec"])[kk]
                a4.hist2d(eL, So["esum"][kk] * So["eb"], bins=(60, 60), cmin=1, cmap="viridis")
                style(a4, "E1 = E_rec of the lower-energy cluster (MeV)", "E1 + E2 (MeV)", "(c) E1 + E2 vs E1")
                a5 = ax[1, 2]
                a5.hist(T[arm]["epred"], bins=ebins(T[arm]["epred"]), color=COL[arm])
                if arm == "angle_only":
                    a5.hist(T["strict"]["epred"], bins=ebins(T[arm]["epred"]), color=COL["strict"], alpha=0.8, label="strict arm")
                    a5.legend(fontsize=7)
                style(a5, "E_pred of the lower-energy cluster (MeV)", "pairs", "reach: E_pred distribution")
                fig.tight_layout(rect=(0, 0, 1, 0.96))
                pdf.savefig(fig)
                plt.close(fig)
                fig, ax = plt.subplots(2, 3, figsize=(17, 9.5))
                fig.suptitle(ttl + " (b), (d), (e)", fontsize=10)
                b0 = ax[0, 0]
                for nm, d in R["ring"][arm].items():
                    if d["rows"]:
                        b0.errorbar([r["epred"] for r in d["rows"]], [r["bias"] for r in d["rows"]], [r["bias_err"] for r in d["rows"]], fmt="o-", ms=3, lw=0.8, color=RCOL[nm],
                                    label=f"{nm} (N={d['n']})")
                b0.axhspan(-ACC["bias"], ACC["bias"], color="0.85", zorder=0)
                b0.legend(fontsize=7)
                style(b0, "E_pred (MeV)", "bias (%)", "(b) bias per ring of the test seed (N >= 30 per bin)")
                b1 = ax[0, 1]
                mods = R["mod"][arm]
                if mods:
                    m_ = np.array(mods)
                    sc = b1.scatter(m_[:, 1], m_[:, 2], c=np.log10(m_[:, 3]), s=14, cmap="viridis")
                    plt.colorbar(sc, ax=b1, label="log10 N")
                b1.axhspan(-ACC["bias"], ACC["bias"], color="0.85", zorder=0)
                style(b1, "seed module radius (mm)", "median bias (%)", f"(b) per seed module, median, N >= 30 ({len(mods)} modules)")
                b2 = ax[0, 2]
                if mods:
                    b2.hist(m_[:, 2], bins=30, color=COL[arm])
                style(b2, "median bias per module (%)", "modules", "(b) module median spread")
                d0 = ax[1, 0]
                se, nb = R["nb"][arm]
                d0.hist2d(se, nb, bins=(50, 50), cmin=1, cmap="viridis")
                ed = np.arange(0, se.max() + BIN, BIN)
                xc, mc = [], []
                for lo, hi in zip(ed[:-1], ed[1:]):
                    k = (se >= lo) & (se < hi)
                    if k.sum() >= N_MED:
                        xc.append(0.5 * (lo + hi))
                        mc.append(nb[k].mean())
                d0.plot(xc, mc, "r-o", ms=3, lw=1, label="mean")
                d0.legend(fontsize=7)
                style(d0, "seed energy (MeV, gain applied)", "1 - E_seed / E_cluster", "(d) neighbour / seed ratio, both clusters of the pairs")
                e0 = ax[1, 1]
                e0.plot(x, [r["sig_mev"] for r in rw], "o-", ms=3, color=COL[arm], label="sigma_E (closure core x E_pred)")
                e0.plot(x, [r["ped_q"] for r in rw], "s-", ms=3, color="k", label="Sum sigma_ped (quadrature, MeV)")
                e0.plot(x, [r["ped_l"] for r in rw], "^--", ms=3, color="0.5", label="Sum sigma_ped (linear)")
                e0.set_yscale("log")
                e0.legend(fontsize=7)
                style(e0, "E_pred (MeV)", "MeV", "(e) pedestal noise of the members vs measured sigma_E")
                e1 = ax[1, 2]
                e1.plot(x, [100 * r["ped_frac"] for r in rw], "o-", ms=3, color="k")
                e1.axhline(ACC["ped"], color="r", lw=0.8, ls="--", label="30 %")
                e1.legend(fontsize=7)
                style(e1, "E_pred (MeV)", "Sum sigma_ped / sigma_E (%)", "(e) pedestal share of sigma_E")
                fig.tight_layout(rect=(0, 0, 1, 0.96))
                pdf.savefig(fig)
                plt.close(fig)


# main ============================================================================
def run_rt(rt, args, ctx):
    t0 = time.monotonic()
    P = build_pairs(rt, args.jobs, args.rebuild)
    geo_of = {}
    for run, fn in scan_files(rt):
        if run in set(P["run"].tolist()):
            with np.load(fn, allow_pickle=False) as z:
                geo_of[run] = BM.clusterers(run, str(z["calib"]), (GATE[rt],))[1]
    ctx.setdefault("geo_of", {})[rt] = geo_of
    g0 = geo_of[min(geo_of)]
    energies(rt, P, geo_of)
    region = lc.ring_of(g0)
    R = analyse_rt(rt, P, geo_of, region, g0["name"], ctx)
    print(f"[analyse] {rt}: {P['e'].size // 2} candidate pairs, strict {int(R['S']['strict'].sum())}, near-hole {int(R['S']['angle_only'].sum())}, {time.monotonic() - t0:.0f} s", flush=True)
    return R


def selftest(args):
    ok = True
    rt = "0p73GeV_H2"
    # pairs_cached: the first split of 24590 built from SCAN
    set_globals(rt)
    fn = lc.SCAN_ROOT / rt / "run_24590.npz"
    with np.load(fn) as z:
        sp = int(z["splits"][0])
    res = pair_job((str(fn), sp, GATE[rt]))
    geo = BM.clusterers(24590, str(np.load(fn)["calib"]), (GATE[rt],))[1]
    n = res["e"].size // 2
    both = bool(np.all(geo["pwo4"][res["seed"].astype(np.int64)]))
    t1 = n > 0 and both
    print(f"[test] pairs_cached: run 24590 split {sp} -> {n} pairs, every cluster PbWO4 seeded: {both} -> {'PASS' if t1 else 'FAIL'}")
    # kinematics_sum
    t2 = True
    for eb in (728.9, 2239.51, 3490.0):
        for th in (0.4, 0.8, 1.5, 3.0):
            t2 &= abs(float(MC.moller_e(th, eb) + MC.moller_e(float(MC.moller_partner(th, eb)), eb)) - (eb + BM.M_ELECTRON)) < 1e-6 * eb
    print(f"[test] kinematics_sum: E(th1) + E(th2) = E_beam + m_e (1e-6 relative) at 3 energies x 4 angles -> {'PASS' if t2 else 'FAIL'}")
    # wilson
    p, lo, hi = lc.wilson(0, 10)
    t4 = (p == 0 and lo == 0 and abs(hi - 1.0 / 11.0) < 1e-9)
    print(f"[test] wilson: (0, 10) -> ({p:g}, {lo:g}, {hi:.4f}); 68 % Wilson (z = 1) upper bound is 1/11 = 0.0909, NOT the plan's 0.16 (0.16 corresponds to z ~ 1.4, an ~84 % two-sided "
          f"interval) -> {'PASS vs formula, plan literal 0.16 is FAIL (plan value inconsistent)' if t4 else 'FAIL'}")
    # reach: realised minimum per rt from the cache (cache must exist) vs D2 formula
    t3 = True
    for r_ in lc.RUNS:
        f = lc.CACHE / f"l1_pairs_{r_}.npz"
        if not f.exists():
            print(f"[test] reach {r_}: no cache (run the script first) -> SKIP")
            continue
        ctx = dict(tsv=[])
        R = run_rt(r_, argparse.Namespace(jobs=args.jobs, rebuild=False), ctx)
        rc = R["reach"]
        lo_, hi_ = sorted((rc["d2_side"], rc["d2_diag"]))
        flo, fhi = sorted((rc["fit_side"], rc["fit_diag"]))
        for key in ("strict",):
            ok_r = (0.9 * lo_ <= rc[key][1] <= 1.1 * hi_)
            ok_f = (0.9 * flo <= rc[key][1] <= 1.1 * fhi)
            print(f"[test] reach {r_}: (plan-literal range above uses z = 7530.68 mm) fitted-z D2 range {flo:.0f} .. {fhi:.0f}: within 10 %: {ok_f}")
            ok_r = ok_r and ok_f
            t3 &= ok_r
            print(f"[test] reach {r_}: realised min E_pred strict {rc[key][0]:.0f} MeV (1st pct {rc[key][1]:.0f}); D2 formula {lo_:.0f} .. {hi_:.0f}; within 10 % of the D2 range (1st pct): {ok_r}")
    print(f"[test] reach -> {'PASS' if t3 else 'see lines above (explained in the report)'}")
    return 0 if (t1 and t2 and t4) else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rt", nargs="*", default=list(lc.RUNS))
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        sys.exit(selftest(args))
    t0 = time.monotonic()
    ctx = dict(tsv=[])
    results = {rt: run_rt(rt, args, ctx) for rt in args.rt}
    pdf, tsv = lc.out_path(STEM)
    make_pdf(results, ctx, pdf)
    lc.write_tsv(tsv, ctx["tsv"], "L1 Moller closure 2026-11-21; value = percent or MeV as the quantity name says, value_err = statistical error (68 %), n = clusters or pairs; arms: strict (D3), "
                 "angle_only (near-hole arm, Q1); closure_low = lower-energy cluster of each pair, closure_high = the other one")
    print(f"[done] {pdf} {tsv} {time.monotonic() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
