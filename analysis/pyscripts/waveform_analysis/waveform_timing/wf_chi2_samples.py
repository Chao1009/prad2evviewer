#!/usr/bin/env python3
"""wf_chi2_samples.py -- chi2/dof of the waveform-method (matched-filter template) time fit on e-p PbWO4 pulses, three H2 energies.

    python3 waveform_analysis/waveform_timing/wf_chi2_samples.py fit [--n-clusters N] [<run type> ...]   # cache per run type
    python3 waveform_analysis/waveform_timing/wf_chi2_samples.py report                                  # PDF + results md

Run from analysis/pyscripts after `source setup_env.sh` (fit needs prad2py; report and the tests do not).

Fit (the time of the timing studies): energy_resolution_benchmark.py (BM) scan, imported, not edited: per PbWO4 waveform the
three-stage matched filter MF.find_pulses with the run type's spline template bank (BM.Bank) and the per-file noise reference
(BM.noise_reference of the first BM.N_REF_EVENTS events), started as BM.run_ref.  Model = start baseline + fitted baseline
offset db (|db| <= 1 sigma) + sum_k A_k s_m(t - t0_k), k = 1 .. 6 pulses; free parameters A_k, t0_k per pulse and db.  The
pulse time is t0 + t50 (BM hit time h_t; red_time / cluster_time use it).  run_ref drops db, so `mf_fit` below repeats run_ref
with db kept (same calls, same order; checked against the stored BM scan hit times, `n_match_bm`).
chi2/dof as pileup_analysis/pileup_rates.py fit(): chi2 = sum over the union of the fitted pulses' fit windows (32 samples from
3 before each onset), unclipped samples only, of (y - model)^2 / V, V = sigma(t, A) variance of MF.variance with noise
sqrt(sigma_ref^2 + 1/12); dof = N_window - 2 k - 1 (A and t0 per pulse, plus db).
Selection (e-p): the cluster_time e-p sample that red_time uses: cluster_time/ct_common.py ep_mask on the e-p cluster table
(cached under output/cluster_time/), i.e. one cluster above 500 MeV x kE, pool seed, seed_e >= 200 MeV x kE, elastic-window
module set, |E/E' - 1| <= 2.5 s_ref, not Moller, RF edge.  The pulses are the PbWO4 members of those clusters (member list of the
BM report dump thr_clusters.npz); the first N_CLUSTERS[run type] clusters of the split in event order.  A member waveform counts as a fit
when MF finds a pulse with t0 + t50 in BM's (PRE_LO, PRE_HI) window whose fit window is not cut by the record end (as a BM hit).
Good: chi2/dof < GOOD_LT; bad: chi2/dof >= GOOD_LT.  Bad categories (first that applies): saturated (a sample at 4095 ADC),
pile-up (k >= 2 fitted pulses), pre-rise dip (a sample of the 4 around the main pulse's onset, 2 before to 1 after the onset
sample, more than DIP_NSIG sigma below the fitted baseline), baseline (30-sample baseline more than 3 sigma from the per-file
reference, so the fit starts from the reference), low amplitude (A_main < LOW_A ADC), shape (one clean pulse whose shape differs
from the template).  |db| at its 1 sigma clip is reported as a flag only: it is set in about a fifth of the good fits too.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WA = HERE.parent
PYS = WA.parent
CACHE = PYS / "output" / "waveform_timing"            # fit caches (output/** is gitignored)
DATA_DIR = Path("/Users/L00338853/work/PRad/data/evio")
STAMP = "20261230"
# run type -> (run, split): one local split per energy, all in the good-run lists / RUN_TYPE_OF of BM
RUNS = {"0p73GeV_H2": (24590, 10), "2p24GeV_H2": (25228, 50), "3p49GeV_H2": (24698, 50)}
LABEL = {"0p73GeV_H2": "0.73 GeV H2", "2p24GeV_H2": "2.24 GeV H2", "3p49GeV_H2": "3.49 GeV H2"}
N_CLUSTERS = {"0p73GeV_H2": 4500, "2p24GeV_H2": 800, "3p49GeV_H2": 800}   # e-p clusters per run type (first in event order of
                            # the split); 0.73 GeV needs more: about 0.4 % of its fits are bad and N_SAMPLE bad ones are drawn
GOOD_LT = 3.0               # good: chi2/dof < this
N_SAMPLE = 100              # good and bad examples per run type
SEED = 20261230             # sample draw
LOW_A = 50.0                # ADC: low-amplitude category
DIP_NSIG = 3.0              # pre-rise dip: a sample this many sigma below the fitted baseline next to the onset
A_BINS = (0.0, 50.0, 200.0, 1000.0, np.inf)           # ADC: good fraction per amplitude bin (results md)
CHI_EDGES = np.logspace(-2, 4, 61)                    # chi2/dof histogram (10 bins per decade), outside -> end bins
TAILS = (10.0, 100.0)
CATS = ("saturated", "pile-up", "pre-rise dip", "baseline", "low amplitude", "shape")


# ------------------------------------------------------------------ pure helpers (no prad2py; tested) --
def chi2_dof(Y, model, mask, var, k):
    """chi2/dof per row: sum over mask of (Y - model)^2 / var divided by dof = mask.sum - 2 k - 1; NaN for k == 0 or dof <= 0."""
    dof = mask.sum(1) - 2 * np.asarray(k) - 1
    with np.errstate(invalid="ignore", divide="ignore"):
        c = (mask * (np.asarray(Y, float) - model) ** 2 / var).sum(1) / dof
    return np.where((np.asarray(k) > 0) & (dof > 0), c, np.nan), dof


def binom(k, n):
    """Fraction k / n and its statistical error: the half-width of the Wilson 68 % interval (the binomial standard error away
    from 0 and 1, not 0 at k = 0 or n); (nan, nan) for n == 0."""
    if n == 0:
        return np.nan, np.nan
    p = k / n
    return p, float(np.sqrt(p * (1 - p) / n + 0.25 / n ** 2) / (1 + 1.0 / n))


def fmt(k, n, digits=1):
    """'p ± err %' (Wilson half-width; more digits until the error shows), '< upper %' / '> lower %' (Wilson 68 % bound 1 / (n + 1)
    from the edge) for k == 0 / k == n; '-' for n == 0."""
    if n == 0:
        return "-"
    if k == 0:
        return f"< {100.0 / (n + 1):.2g} %"
    if k == n:
        return f"> {100.0 - 100.0 / (n + 1):.{max(digits, int(np.ceil(-np.log10(100.0 / (n + 1)))) + 1)}f} %"
    p, e = binom(k, n)
    while round(100 * e, digits) == 0 and digits < 4:
        digits += 1
    return f"{100 * p:.{digits}f} ± {100 * e:.{digits}f} %"


def summary(chi2):
    """Numbers of the chi2/dof distribution: n, good fraction (< GOOD_LT) and its error, median, 90 / 99 % quantiles, tail
    fractions above TAILS, and the histogram on CHI_EDGES (values outside go to the end bins)."""
    x = np.asarray(chi2, float)
    x = x[np.isfinite(x)]
    n = x.size
    out = dict(n=n)
    out["good"], out["good_err"] = binom(int((x < GOOD_LT).sum()), n)
    out["median"] = float(np.median(x)) if n else np.nan
    out["q90"], out["q99"] = (float(np.quantile(x, q)) if n else np.nan for q in (0.9, 0.99))
    for t in TAILS:
        out[f"gt{t:g}"], out[f"gt{t:g}_err"] = binom(int((x > t).sum()), n)
    out["hist"] = np.histogram(np.clip(x, CHI_EDGES[0] * 1.0001, CHI_EDGES[-1] * 0.9999), CHI_EDGES)[0]
    return out


def pre_rise_dip(Y, level, t0, sig, dt=4.0):
    """[n] bool: a sample among the 4 around the onset t0 (ns), sample ceil(t0 / dt) - 2 to + 1, lies more than DIP_NSIG sig below
    the baseline level."""
    Y = np.asarray(Y, float)
    i0 = np.ceil(np.asarray(t0) / dt).astype(np.int64)[:, None] + np.arange(-2, 2)[None, :]
    v = np.take_along_axis(Y, np.clip(i0, 0, Y.shape[1] - 1), axis=1) - np.asarray(level, float)[:, None]
    return (v < -DIP_NSIG * np.asarray(sig, float)[:, None]).any(1)


def classify(nclip, k, dip, far, a_main):
    """Bad-fit category index into CATS per row (first that applies)."""
    nclip, k, a = (np.asarray(v) for v in (nclip, k, a_main))
    dip, far = (np.asarray(v, bool) for v in (dip, far))
    return np.select([nclip > 0, k >= 2, dip, far, a < LOW_A], [0, 1, 2, 3, 4], 5)


def pick(chi2, n, seed=SEED):
    """Indices of up to n good and up to n bad rows, drawn at random without replacement (fixed seed), each sorted."""
    rng = np.random.default_rng(seed)
    c = np.asarray(chi2, float)
    good, bad = np.flatnonzero(c < GOOD_LT), np.flatnonzero(c >= GOOD_LT)
    draw = lambda ix: np.sort(rng.choice(ix, min(n, ix.size), replace=False)) if ix.size else ix   # noqa: E731
    return draw(good), draw(bad)


# ------------------------------------------------------------------ selection --
def ep_clusters(run, split, n_clusters):
    """The e-p clusters of one split (ct_common.ep_mask on the cached e-p table) joined to the BM report dump for their members:
    dict EVIO event number -> (seed module index, PbWO4 member module indices), the first n_clusters by event number, and the
    cut flow of the run."""
    sys.path.insert(0, str(WA / "cluster_time"))
    import ct_common as K
    tab = K._table(run, ep=True)
    sel, _, flow = K.ep_mask(run, tab)
    m = sel & (tab["split"] == split)
    keys = K._key(tab["split"][m], tab["ev_number"][m], tab["seed"][m])
    rt = K.RUN_TYPE[run]
    z = np.load(os.path.join(K.EP_DIR, K.EP_CFG[rt]["dir"], "thr_clusters.npz"))
    off = np.r_[0, np.cumsum(z["nmem"])]
    irun = np.flatnonzero(z["run"] == run)
    d = K.ep_dump(run)                                       # same rows as irun, with ev_number
    kd = K._key(d["split"], d["ev_number"], d["seed"])
    pos = {int(q): i for i, q in enumerate(kd)}
    pwo4 = np.asarray(tab["mod_pwo4"], bool)
    out = {}
    for q in sorted(keys.tolist(), key=lambda q: (q >> 12) & ((1 << 28) - 1)):
        i = irun[pos[q]]
        mem = z["mi"][off[i]:off[i + 1]]
        out[int((q >> 12) & ((1 << 28) - 1))] = (int(q & 4095), mem[pwo4[mem]].astype(np.int64))
        if len(out) >= n_clusters:
            break
    return out, flow, int(m.sum())


# ------------------------------------------------------------------ fit --
def mf_fit(BM, mf, Y, m, sig, b_ref):
    """BM.run_ref with the baseline offset kept: t0, a, v, trunc [n, KMAX], far [n], start baseline [n], db [n]."""
    F32, KMAX, DT, LEAD, LW = BM.F32, BM.KMAX, BM.DT, BM.LEAD, BM.LW
    Yf = Y.astype(F32)
    n, ns = Yf.shape
    ped = BM.pedestal(Yf)
    far = np.abs(ped - b_ref) > BM.START_NSIGMA * sig
    base = np.where(far, b_ref, ped).astype(F32)
    y = Yf - base[:, None]
    clipped = (Yf >= BM.OVERFLOW).any(axis=1)
    cand = ((y[:, :-2] + y[:, 1:-1] + y[:, 2:]) * (1.0 / 3.0)).max(axis=1) > np.maximum(BM.CAND_NSIGMA * sig, 3.0)
    W = (Yf < BM.OVERFLOW).astype(F32)
    T0, A, V = np.zeros((n, KMAX), F32), np.zeros((n, KMAX), F32), np.zeros((n, KMAX), bool)
    DB = np.zeros(n, F32)
    for masked in (False, True):
        sel = np.nonzero(cand & (clipped == masked))[0]
        if sel.size == 0:
            continue
        ys, ms, w = y[sel], m[sel], W[sel] if masked else None
        if masked:
            ys = ys * w
        t0, a, v, db = mf.find_pulses(ys, w, ms, sig[sel])
        if masked:
            v &= ~mf.bad_clipped(v, t0, w, ms, ns)[:, None]
        T0[sel], A[sel], V[sel], DB[sel] = t0, np.where(v, a, 0.0), v, np.where(v.any(axis=1), db, 0.0)
    trunc = V & (np.ceil(T0 / DT).astype(np.int64) - LEAD + LW > ns)
    return T0, A, V, trunc, far, base, DB, W


def fit(rt, n_clusters, log=print):
    """Fit the e-p PbWO4 member waveforms of one run type's split and write CACHE/fits_<rt>.npz."""
    sys.path.insert(0, str(WA))
    import energy_resolution_benchmark as BM
    from prad2py import dec
    t_start = time.monotonic()
    run, split = RUNS[rt]
    evio = DATA_DIR / f"prad_{run:06d}.evio.{split:05d}"
    targets, flow, n_ep_split = ep_clusters(run, split, n_clusters)
    last_ev = max(targets)
    cfg = BM.run_config(run)
    core = BM.build(run, str(BM.DB_DIR / cfg["calib"]))
    hycal = core.hycal
    mods = [hycal.module(i) for i in range(hycal.module_count())]
    names, n_mod = np.array([q.name for q in mods]), len(mods)
    pwo4 = np.array([bool(q.is_pwo4()) for q in mods])
    dead = set(cfg["dead"])
    bank_path = BM.BANK_ROOT / rt / f"templates_{rt}.npz"
    bank = BM.Bank(bank_path, names, pwo4)
    mf = BM.MF(bank)
    t50, _ = BM.template_columns(bank_path, names)
    crate_map = {int(r.tag): int(r.crate) for r in core.daq_cfg.roc_tags}
    cache = {}

    def channels(fe):                                        # BM.scan channels(): live HyCal modules
        for ri in range(fe.nrocs):
            roc = fe.roc(ri)
            crate = crate_map.get(roc.tag) if roc.present else None
            if crate is None:
                continue
            for sl in roc.present_slots():
                slot = roc.slot(sl)
                for c in slot.present_channels():
                    mi = cache.get((roc.tag, sl, c))
                    if mi is None:
                        q = hycal.module_by_daq(crate, sl, c)
                        mi = cache[(roc.tag, sl, c)] = q.index if (q is not None and q.is_hycal() and q.name not in dead) else -1
                    if mi >= 0:
                        yield mi, slot.channel(c)

    def events():                                            # BM.scan events(): decoded physics events
        ch = dec.EvChannel()
        ch.set_config(core.daq_cfg)
        if ch.open_auto(str(evio)) != dec.Status.success:
            sys.exit(f"[ERROR] cannot open {evio}")
        while ch.read() == dec.Status.success:
            if not ch.scan() or ch.get_event_type() != dec.EventType.Physics:
                continue
            for i in range(ch.get_n_events()):
                d = ch.decode_event(i, with_ssp=False)
                if d["ok"]:
                    yield d["event"]

    # noise reference: BM.scan reference() (first N_REF_EVENTS decoded events, PbWO4, good waveforms)
    rows, mi_ = [], []
    for nev, fe in enumerate(events(), 1):
        for mi, cd in channels(fe):
            if pwo4[mi] and cd.nsamples == BM.NS_EXPECT:
                rows.append(np.asarray(cd.samples, dtype=np.uint16))
                mi_.append(mi)
        if nev >= BM.N_REF_EVENTS:
            break
    R, mi_ = np.stack(rows), np.array(mi_)
    good = ~BM.bad_waveform(R)
    b_ref, sig_ref = BM.noise_reference(R[good, :BM.PED_NSAMPLES], mi_[good], n_mod)
    del R, rows
    log(f"[{rt}] run {run} split {split}: {len(targets)} e-p clusters (of {n_ep_split} in the split), reference done "
        f"{time.monotonic() - t_start:.0f} s", flush=True)

    Y, ev_l, mod_l, seed_l = [], [], [], []
    n_events = n_found = 0
    for fe in events():
        n_events += 1
        if fe.info.trigger_bits != BM.PHYSICS_BITS:
            continue
        evn = int(fe.info.event_number)
        if evn in targets:
            n_found += 1
            seed, mem = targets[evn]
            want = set(mem.tolist())
            for mi, cd in channels(fe):
                if mi in want and cd.nsamples == BM.NS_EXPECT:
                    Y.append(np.asarray(cd.samples, dtype=np.uint16))
                    ev_l.append(evn)
                    mod_l.append(mi)
                    seed_l.append(mi == seed)
        if evn >= last_ev:
            break
    Y, ev_a, mod_a, seed_a = np.stack(Y), np.array(ev_l, np.int64), np.array(mod_l, np.int64), np.array(seed_l)
    n_members = len(Y)
    bad = BM.bad_waveform(Y)
    Y, ev_a, mod_a, seed_a = Y[~bad], ev_a[~bad], mod_a[~bad], seed_a[~bad]
    m = bank.row[mod_a]
    sig = sig_ref[mod_a].astype(BM.F32)
    out = [mf_fit(BM, mf, Y[i:i + BM.BLOCK], m[i:i + BM.BLOCK], sig[i:i + BM.BLOCK], b_ref[mod_a[i:i + BM.BLOCK]])
           for i in range(0, len(Y), BM.BLOCK)]
    t0, a, v, trunc, far, base, db, W = (np.concatenate([o[q] for o in out]) for q in range(8))
    ns = Y.shape[1]
    S = np.stack([mf.basis(m, t0[:, k], ns) for k in range(BM.KMAX)], axis=1)
    model = base[:, None] + db[:, None] + np.einsum("nk,nks->ns", np.where(v, a, 0.0), S)
    mask = BM.MF.windows(t0, v, ns) & (W > 0)
    noise = np.sqrt(sig.astype(np.float64) ** 2 + 1.0 / 12.0)
    var = mf.variance(m, t0, a, v, noise, ns)
    k = v.sum(1)
    chi2, dof = chi2_dof(Y, model, mask, var, k)
    t = t0 + t50[mod_a][:, None]
    inw = v & (t > BM.PRE_LO) & (t < BM.PRE_HI)
    j = np.argmax(np.where(inw, a, -1.0), axis=1)            # main pulse: largest in-window amplitude
    r = np.arange(len(Y))
    tm = v.any(1) & trunc[r, np.argmax(np.where(v, a, -1.0), axis=1)]   # BM: main pulse's fit window cut by the record end
    keep = inw.any(1) & ~tm
    tf = np.arange(0.0, BM.DT * ns, 1.0, dtype=BM.F32)        # 1 ns grid for the drawn model
    fine = np.stack([np.where(v[:, kk, None], a[:, kk, None], 0.0) * bank.shape(m[:, None], tf[None, :] - t0[:, kk, None])
                     for kk in range(BM.KMAX)], axis=1)
    # check against the BM scan hit time of the same (event, module), if the scan is on disk
    n_match = -1
    scan = sorted((PYS / "output" / "energy_resolution" / "scan" / rt).glob(f"run_{run}*.npz"))
    if scan:
        z = np.load(scan[0], allow_pickle=True)
        es = np.flatnonzero(z["ev_split"] == split)
        evmap = dict(zip(z["ev_number"][es].tolist(), es.tolist()))
        hk = z["h_ev"].astype(np.int64) * 4096 + z["h_mod"].astype(np.int64)
        okh = ~z["h_extra"]
        hk, ht = hk[okh], z["h_t"][okh]
        o = np.argsort(hk)
        q = np.array([evmap.get(int(e), -1) for e in ev_a[keep]]) * 4096 + mod_a[keep]
        p = np.minimum(np.searchsorted(hk[o], q), hk.size - 1)
        hit = hk[o][p] == q
        n_match = int((hit & (np.abs(ht[o][p] - t[keep, j[keep]]) < 1e-3)).sum())
    a_main = a[r, j]
    dbc = np.abs(db) >= 0.99 * BM.BASE_CLIP * sig
    sel = keep
    res = dict(rt=rt, run=run, split=split, evio=str(evio), n_events=n_events, n_found=n_found, n_clusters=len(targets),
               n_ep_split=n_ep_split, n_members=n_members, n_bad_wf=int(bad.sum()), n_nohit=int((~inw.any(1)).sum()),
               n_trunc=int((inw.any(1) & tm).sum()), n_match_bm=n_match, bank=str(bank_path.relative_to(PYS)),
               flow_keys=np.array(list(flow)), flow_vals=np.array(list(flow.values())),
               Y=Y[sel], ev=ev_a[sel], mod=mod_a[sel], name=names[mod_a[sel]], seed=seed_a[sel], chi2=chi2[sel], dof=dof[sel],
               k=k[sel], t_main=t[r, j][sel], a_main=a_main[sel], t0=t0[sel], a=np.where(v, a, 0.0)[sel], base=base[sel],
               db=db[sel], far=far[sel], db_clip=dbc[sel], nclip=(Y >= BM.OVERFLOW).sum(1)[sel], sig=sig[sel],
               mask=mask[sel], fine=fine[sel].astype(np.float32), tf=tf)
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE / f"fits_{rt}.npz", **res)
    log(f"[{rt}] {n_found} events, {n_members} member waveforms, {int(sel.sum())} fits "
        f"(BM time match {n_match}); {time.monotonic() - t_start:.0f} s", flush=True)


# ------------------------------------------------------------------ report --
def load(rt):
    z = np.load(CACHE / f"fits_{rt}.npz", allow_pickle=False)
    d = {q: z[q] for q in z.files}
    r = np.arange(d["k"].size)
    j = np.argmax(d["a"] == d["a_main"][:, None], axis=1)                 # the timed pulse
    d["dip"] = pre_rise_dip(d["Y"], d["base"] + d["db"], d["t0"][r, j], d["sig"])
    d["cat"] = classify(d["nclip"], d["k"], d["dip"], d["far"], d["a_main"])
    return d


def panel(ax, d, i, bad):
    ns = d["Y"].shape[1]
    tt = 4.0 * np.arange(ns)
    y = d["Y"][i].astype(float)
    lo = max(0, int(np.flatnonzero(d["mask"][i])[0]) - 6) if d["mask"][i].any() else 0
    hi = min(ns, int(np.flatnonzero(d["mask"][i])[-1]) + 8) if d["mask"][i].any() else ns
    ax.axvspan(tt[lo], tt[hi - 1], color="0.93", lw=0)
    w = d["mask"][i]
    ax.plot(tt[~w], y[~w], ".", ms=2.0, color="0.6")
    ax.plot(tt[w], y[w], ".", ms=2.5, color="k")
    b = d["base"][i] + d["db"][i]
    f = d["fine"][i]
    ax.plot(d["tf"], b + f.sum(0), "-", lw=0.9, color="C3")
    if d["k"][i] >= 2:
        for kk in range(f.shape[0]):
            if f[kk].any():
                ax.plot(d["tf"], b + f[kk], "--", lw=0.6, color="C0")
    ax.axhline(b, lw=0.5, color="C2")
    ax.axvline(d["t_main"][i], lw=0.5, color="C1")
    ax.set_xlim(0, 4.0 * ns)
    top = max(y.max(), b + f.sum(0).max())
    ax.set_ylim(min(y.min(), b) - 0.05 * (top - b) - 2, top + 0.30 * (top - b) + 2)
    txt = (f"{d['name'][i]}{' seed' if d['seed'][i] else ''}  ev {d['ev'][i]}\n"
           f"t={d['t_main'][i]:.2f} ns  A={d['a_main'][i]:.0f} ADC  k={d['k'][i]}\n"
           f"chi2/dof={d['chi2'][i]:.2f} ({d['dof'][i]})" + (f"  [{CATS[d['cat'][i]]}]" if bad else ""))
    ax.text(0.02, 0.97, txt, transform=ax.transAxes, va="top", ha="left", fontsize=5.2, family="monospace")
    ax.tick_params(labelsize=5)


def report():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    data = {rt: load(rt) for rt in RUNS if (CACHE / f"fits_{rt}.npz").exists()}
    if not data:
        sys.exit(f"[ERROR] no fit caches in {CACHE}; run `fit` first")
    pdf_path = HERE / f"wf_chi2_samples_{STAMP}.pdf"
    md = [f"# Waveform-method time fit: chi2/dof of e-p PbWO4 pulses ({STAMP})", "",
          "Purpose: how well the matched-filter template fit that gives the PbWO4 hit time (BM scan, used by red_time and "
          "cluster_time) describes the e-p pulses, per beam energy; good = chi2/dof < 3.  Script `wf_chi2_samples.py` (definitions "
          f"in its docstring); figures in `wf_chi2_samples_{STAMP}.pdf`.  Errors: half-width of the Wilson 68 % interval.", "",
          "| energy | run / split | e-p clusters | fits | good (chi2/dof < 3) | median chi2/dof | 90 % / 99 % quantile | > 10 | > 100 | seeds good |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    cat_rows, amp_rows, flag_rows = [], [], []
    pct = lambda q: fmt(int(q.sum()), q.size)   # noqa: E731
    with PdfPages(pdf_path) as pdf:
        fig = plt.figure(figsize=(8.5, 11))
        lines = [f"Waveform-method time fit: chi2/dof of e-p PbWO4 pulses  ({STAMP})", ""]
        for rt, d in data.items():
            lines += [f"{LABEL[rt]}: run {d['run']} split {d['split']:05d} ({os.path.basename(str(d['evio']))}), "
                      f"{d['n_events']} events read,",
                      f"   {d['n_clusters']} e-p clusters (first in event order; {d['n_ep_split']} in the split), "
                      f"{d['n_members']} PbWO4 member waveforms,",
                      f"   {d['n_bad_wf']} bad waveforms (0 or undershoot), {d['n_nohit']} without an in-window pulse, "
                      f"{d['n_trunc']} truncated -> {d['chi2'].size} fits;",
                      f"   bank {d['bank']};", f"   time equal to the BM scan hit time (< 1 ps): {d['n_match_bm']} of {d['chi2'].size}", ""]
        lines += ["Fit (energy_resolution_benchmark.py MF, the time of red_time / cluster_time):",
                  "  three-stage matched filter + joint fit with the run type's per-module spline template s_m,",
                  "  model = baseline + db + sum_k A_k s_m(t - t0_k), k <= 6 pulses, |db| <= 1 sigma; time = t0 + t50 of the",
                  "  largest pulse with 100 < t < 200 ns.",
                  "chi2 = sum over the fit windows (32 samples from 3 before each onset, unclipped) of (y - model)^2 / V,",
                  "  V = sigma_ref^2 + 1/12 + (A shape_sigma(t) sqrt(a_band / max(A, 20)))^2 (per-file noise reference,",
                  "  template shape scatter); dof = N_window - 2 k - 1 (A, t0 per pulse and db).  As pileup_rates.py.",
                  "Selection: cluster_time e-p sample (ct_common.ep_mask): one cluster > 500 MeV x E/2.24 GeV, pool seed",
                  "  (r < 200 mm, not rows/cols 15-20), seed >= 200 MeV x kE, elastic-window module set, |E/E' - 1| <= 2.5 s_ref,",
                  "  not Moller, RF edge; pulses = PbWO4 members of the cluster (BM report dump).",
                  f"Good: chi2/dof < {GOOD_LT:g}; bad: >= {GOOD_LT:g}.  Examples: {N_SAMPLE} good and {N_SAMPLE} bad drawn at random",
                  f"  (numpy seed {SEED}).  Bad categories, first that applies: saturated (sample at 4095), pile-up (k >= 2),",
                  f"  pre-rise dip (a sample of onset sample -2 .. +1 > {DIP_NSIG:g} sigma below the fitted baseline), baseline",
                  f"  (30-sample baseline > 3 sigma from the per-file reference), low amplitude (A < {LOW_A:g} ADC), shape.",
                  "Panels: black dots = samples in the fit windows (grey band), grey = outside; red = fit; blue dashed =",
                  "  single pulses (k >= 2); green = fitted baseline; orange = fitted time."]
        fig.text(0.05, 0.96, "\n".join(lines), va="top", ha="left", fontsize=7.2, family="monospace")
        pdf.savefig(fig)
        plt.close(fig)
        for rt, d in data.items():
            s, ss = summary(d["chi2"]), summary(d["chi2"][d["seed"]])
            bad = d["chi2"] >= GOOD_LT
            nb = int(bad.sum())
            cnt = np.bincount(d["cat"][bad], minlength=len(CATS))
            gi, bi = pick(d["chi2"], N_SAMPLE)
            cs = np.bincount(d["cat"][bi], minlength=len(CATS))
            fig, ax0 = plt.subplots(figsize=(8.5, 6))
            axs = [ax0]
            ctr = np.sqrt(CHI_EDGES[:-1] * CHI_EDGES[1:])
            axs[0].step(ctr, s["hist"], where="mid", color="k", label=f"all members (N={s['n']})")
            axs[0].step(ctr, ss["hist"], where="mid", color="C3", label=f"seeds (N={ss['n']})")
            axs[0].axvline(GOOD_LT, color="C1", ls="--", lw=1, label=f"chi2/dof = {GOOD_LT:g}")
            axs[0].set_xscale("log")
            axs[0].set_yscale("log")
            axs[0].set_xlabel("chi2/dof (end bins hold under- and overflow)")
            axs[0].set_ylabel("fits per bin")
            axs[0].set_title(f"{LABEL[rt]}, run {d['run']} split {d['split']:05d}: chi2/dof of the waveform time fit")
            axs[0].legend(fontsize=7, loc="upper right")
            nx = lambda x, t: int((x > t).sum())   # noqa: E731
            chi, chs = d["chi2"], d["chi2"][d["seed"]]
            txt = (f"good (<{GOOD_LT:g}): {fmt(int((chi < GOOD_LT).sum()), s['n'])}\n"
                   f"seeds good: {fmt(int((chs < GOOD_LT).sum()), ss['n'])}\n"
                   f"median {s['median']:.2f}, q90 {s['q90']:.2f}, q99 {s['q99']:.1f}\n"
                   f">10: {fmt(nx(chi, 10.0), s['n'], 2)}\n>100: {fmt(nx(chi, 100.0), s['n'], 2)}\nbad {nb}:\n" + "\n".join(f"  {c} {cnt[i]}" for i, c in enumerate(CATS)))
            axs[0].text(0.62, 0.80, txt, transform=axs[0].transAxes, va="top", fontsize=6.5, family="monospace")
            fig.tight_layout()
            pdf.savefig(fig, dpi=150)
            plt.close(fig)
            for kind, idx in (("good", gi), ("bad", bi)):
                for p0 in range(0, max(len(idx), 1), 20):
                    fig, axs = plt.subplots(5, 4, figsize=(8.5, 11))
                    for ax, i in zip(axs.flat, idx[p0:p0 + 20]):
                        panel(ax, d, i, kind == "bad")
                    for ax in axs.flat[len(idx[p0:p0 + 20]):]:
                        ax.axis("off")
                    fig.suptitle(f"{LABEL[rt]} run {d['run']}: {kind} fits (chi2/dof {'<' if kind == 'good' else '>='} {GOOD_LT:g}), "
                                 f"{p0 + 1}-{min(p0 + 20, len(idx))} of {len(idx)} drawn; x: ns, y: ADC", fontsize=8)
                    fig.tight_layout(rect=(0, 0, 1, 0.98))
                    pdf.savefig(fig)
                    plt.close(fig)
            md.append(f"| {LABEL[rt]} | {d['run']} / {d['split']:05d} | {d['n_clusters']} | {s['n']} | "
                      f"{fmt(int((chi < GOOD_LT).sum()), s['n'])} | {s['median']:.2f} | {s['q90']:.2f} / {s['q99']:.1f} | "
                      f"{fmt(nx(chi, 10.0), s['n'], 2)} | {fmt(nx(chi, 100.0), s['n'], 2)} | "
                      f"{fmt(int((chs < GOOD_LT).sum()), ss['n'])} (N={ss['n']}) |")
            amp_rows.append(f"| {LABEL[rt]} | " + " | ".join(
                pct(d["chi2"][(d["a_main"] >= lo) & (d["a_main"] < hi)] < GOOD_LT) + f" (N={int(((d['a_main'] >= lo) & (d['a_main'] < hi)).sum())})"
                for lo, hi in zip(A_BINS[:-1], A_BINS[1:])) + " |")
            flag_rows.append(f"| {LABEL[rt]} | " + " | ".join(f"{pct(f[~bad])} / {pct(f[bad])}" for f in (
                d["dip"], d["db_clip"], d["a_main"] < LOW_A, d["k"] >= 2)) + " |")
            cat_rows.append(f"| {LABEL[rt]} | {nb} | " + " | ".join(f"{cnt[i]} ({fmt(cnt[i], nb)})" for i in range(len(CATS)))
                            + f" | {len(bi)}: " + ", ".join(f"{c} {cs[i]}" for i, c in enumerate(CATS)) + " |")
    md += ["", "Good fraction per amplitude bin of the timed pulse:", "",
           "| energy | " + " | ".join(f"A {lo:g}-{hi:g} ADC" for lo, hi in zip(A_BINS[:-1], A_BINS[1:])) + " |",
           "|---|" + "---|" * (len(A_BINS) - 1)] + amp_rows
    md += ["", "Flag rates among good and bad fits (flags not exclusive; dip: pre-rise dip, db clip: baseline offset at its 1 sigma "
           "clip):", "", "| energy | dip good / bad | db clip good / bad | A < 50 ADC good / bad | k >= 2 good / bad |",
           "|---|---|---|---|---|"] + flag_rows
    md += ["", "Bad fits (chi2/dof >= 3) by category (first that applies: saturated, pile-up k >= 2, pre-rise dip, baseline, "
           "A < 50 ADC, shape), "
           "all bad fits and the 100 drawn for the PDF:", "",
           "| energy | bad fits | " + " | ".join(CATS) + " | drawn |", "|---|---|" + "---|" * len(CATS) + "---|"] + cat_rows
    md_path = HERE / f"results_{STAMP}.md"
    old = md_path.read_text() if md_path.exists() else ""
    keep = old[old.index("## Observations"):] if "## Observations" in old else ""   # hand-written section survives a rerun
    md_path.write_text("\n".join(md) + "\n" + ("\n" + keep if keep else ""))
    print(f"[report] {pdf_path} ({pdf_path.stat().st_size / 1e6:.2f} MB), {HERE / f'results_{STAMP}.md'}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    f = sp.add_parser("fit")
    f.add_argument("--n-clusters", type=int, default=None, help="default: N_CLUSTERS of the run type")
    f.add_argument("rts", nargs="*", default=list(RUNS))
    sp.add_parser("report")
    a = ap.parse_args()
    if a.cmd == "fit":
        for rt in a.rts:
            fit(rt, a.n_clusters or N_CLUSTERS[rt])
    else:
        report()


if __name__ == "__main__":
    main()
