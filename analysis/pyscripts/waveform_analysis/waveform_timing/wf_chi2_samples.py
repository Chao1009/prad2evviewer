#!/usr/bin/env python3
"""wf_chi2_samples.py -- chi2/dof of the waveform-method (matched-filter template) time fit on e-p PbWO4 pulses, three H2 energies.

    python3 waveform_analysis/waveform_timing/wf_chi2_samples.py fit [<run type> ...]     # cache per run type
    python3 waveform_analysis/waveform_timing/wf_chi2_samples.py report [--members]       # PDF + results md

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
module set, |E/E' - 1| <= 2.5 s_ref, not Moller, RF edge.  Every selected cluster of the split is joined on (split, event number,
seed) to the BM report dump thr_clusters.npz for its energies and member list (checked: seed in the list and the highest-energy
member, window and Moller cuts recomputed from the dump).  The e-p pulse is the seed module's waveform (default sample); the other
PbWO4 members are fitted for the first N_MEMBER_CLUSTERS clusters only (report --members).  A waveform counts as a fit when MF
finds a pulse with t0 + t50 in BM's (PRE_LO, PRE_HI) window whose fit window is not cut by the record end (as a BM hit).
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
N_MEMBER_CLUSTERS = 800     # members other than the seed are fitted for the first this many e-p clusters of the split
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
def ep_clusters(run, split, log=print):
    """Every e-p cluster of one split (ct_common.ep_mask on the cached e-p table) joined to the BM report dump on (split, EVIO event
    number, seed): dict event number -> cluster dict (seed, PbWO4 members, e (corrected), er (raw), e_seed (raw seed energy), ep
    (E' at the seed centre), dev = e / ep - 1, cut = YIELD_NSIGMA s_ref), the run's cut flow and the verification counts."""
    sys.path.insert(0, str(WA / "cluster_time"))
    import ct_common as K
    tab = K._table(run, ep=True)
    sel, _, flow = K.ep_mask(run, tab)
    m = sel & (tab["split"] == split)
    keys = K._key(tab["split"][m], tab["ev_number"][m], tab["seed"][m])
    rt = K.RUN_TYPE[run]
    c = K.EP_CFG[rt]
    with np.load(os.path.join(K.EP_DIR, c["dir"], "thr_clusters.npz")) as f:   # arrays read once (NpzFile reloads per access)
        z = {q: f[q] for q in ("nmem", "run", "mi", "me", "e", "er", "x", "y")}
    off = np.r_[0, np.cumsum(z["nmem"])]
    irun = np.flatnonzero(z["run"] == run)
    d = K.ep_dump(run)                                       # same rows as irun, with ev_number
    kd = K._key(d["split"], d["ev_number"], d["seed"])
    pos = {int(q): i for i, q in enumerate(kd)}
    pwo4 = np.asarray(tab["mod_pwo4"], bool)
    mx, my = np.asarray(tab["mod_x"]), np.asarray(tab["mod_y"])
    cut = K.YIELD_NSIGMA * c["s_ref"]
    out, chk = {}, dict(n_selected_split=int(m.sum()), n_joined=0, seed_not_member=0, seed_not_max=0, window_fail=0,
                        moller=0, not_pwo4_seed=0)
    for q in sorted(keys.tolist(), key=lambda q: (q >> 12) & ((1 << 28) - 1)):
        i = irun[pos[q]]                                     # KeyError here would mean a cluster without its dump row
        seed = int(q & 4095)
        mi, me = z["mi"][off[i]:off[i + 1]].astype(np.int64), z["me"][off[i]:off[i + 1]]
        e, er = float(z["e"][i]), float(z["er"][i])
        ep = float(K.e_elastic(K.theta_deg(mx[seed], my[seed], c["hz"]), c["ebeam"], K.MASS[c["target"]]))
        isd = mi == seed
        e_seed = float(me[isd].max()) if isd.any() else np.nan
        chk["n_joined"] += 1
        chk["seed_not_member"] += int(not isd.any())
        chk["seed_not_max"] += int(isd.any() and e_seed < me.max())
        chk["window_fail"] += int(abs(e / ep - 1.0) > cut)
        chk["moller"] += int(K.moller_tag(np.array([e]), np.array([z["x"][i]]), np.array([z["y"][i]]), rt)[0])
        chk["not_pwo4_seed"] += int(not pwo4[seed])
        out[int((q >> 12) & ((1 << 28) - 1))] = dict(seed=seed, members=np.unique(mi[pwo4[mi]]), e=e, er=er, e_seed=e_seed, ep=ep,
                                                     dev=e / ep - 1.0, cut=cut)
    th = K.theta_deg(mx[[v["seed"] for v in out.values()]], my[[v["seed"] for v in out.values()]], c["hz"])
    epr = K.e_elastic(np.array([th.min(), th.max()]), c["ebeam"], K.MASS[c["target"]])
    chk["e_lo"], chk["e_hi"] = float(epr.min() * (1 - cut)), float(epr.max() * (1 + cut))
    chk["ep_lo"], chk["ep_hi"], chk["cut"], chk["ebeam"] = float(epr.min()), float(epr.max()), cut, c["ebeam"]
    log(f"[select] run {run} split {split}: flow (run) {flow}; checks {chk}", flush=True)
    return out, flow, chk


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


def fit(rt, log=print):
    """Fit the seed waveforms of every e-p cluster of one run type's split (and the other PbWO4 members of the first
    N_MEMBER_CLUSTERS clusters) and write CACHE/fits_<rt>.npz."""
    sys.path.insert(0, str(WA))
    import energy_resolution_benchmark as BM
    from prad2py import dec
    t_start = time.monotonic()
    run, split = RUNS[rt]
    evio = DATA_DIR / f"prad_{run:06d}.evio.{split:05d}"
    targets, flow, chk = ep_clusters(run, split, log)
    member_ev = set(sorted(targets)[:N_MEMBER_CLUSTERS])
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
    log(f"[{rt}] run {run} split {split}: {len(targets)} e-p clusters, reference done "
        f"{time.monotonic() - t_start:.0f} s", flush=True)

    Y, ev_l, mod_l, seed_l, cl_l = [], [], [], [], []
    n_events = n_found = 0
    for fe in events():
        n_events += 1
        if fe.info.trigger_bits != BM.PHYSICS_BITS:
            continue
        evn = int(fe.info.event_number)
        if evn in targets:
            n_found += 1
            cl = targets[evn]
            want = set(cl["members"].tolist()) if evn in member_ev else {cl["seed"]}
            for mi, cd in channels(fe):
                if mi in want and cd.nsamples == BM.NS_EXPECT:
                    Y.append(np.asarray(cd.samples, dtype=np.uint16))
                    ev_l.append(evn)
                    mod_l.append(mi)
                    seed_l.append(mi == cl["seed"])
                    cl_l.append(cl)
        if evn >= last_ev:
            break
    Y, ev_a, mod_a, seed_a = np.stack(Y), np.array(ev_l, np.int64), np.array(mod_l, np.int64), np.array(seed_l)
    clq = {q: np.array([c[q] for c in cl_l]) for q in ("seed", "e", "er", "e_seed", "ep", "dev", "cut")}
    n_wf, n_wf_seed = len(Y), int(seed_a.sum())
    bad = BM.bad_waveform(Y)
    n_bad_seed = int((bad & seed_a).sum())
    Y, ev_a, mod_a, seed_a = Y[~bad], ev_a[~bad], mod_a[~bad], seed_a[~bad]
    clq = {q: v[~bad] for q, v in clq.items()}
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
    n_match = n_match_seed = -1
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
        ok = hit & (np.abs(ht[o][p] - t[keep, j[keep]]) < 1e-3)
        n_match, n_match_seed = int(ok.sum()), int((ok & seed_a[keep]).sum())
    a_main = a[r, j]
    dbc = np.abs(db) >= 0.99 * BM.BASE_CLIP * sig
    sel = keep
    res = dict(rt=rt, run=run, split=split, evio=str(evio), n_events=n_events, n_found=n_found, n_clusters=len(targets),
               n_member_clusters=len(member_ev), n_wf=n_wf, n_wf_seed=n_wf_seed, n_bad_wf=int(bad.sum()), n_bad_wf_seed=n_bad_seed,
               n_nohit=int((~inw.any(1)).sum()), n_nohit_seed=int((~inw.any(1) & seed_a).sum()),
               n_trunc=int((inw.any(1) & tm).sum()), n_trunc_seed=int((inw.any(1) & tm & seed_a).sum()),
               n_match_bm=n_match, n_match_bm_seed=n_match_seed, bank=str(bank_path.relative_to(PYS)),
               flow_keys=np.array(list(flow)), flow_vals=np.array(list(flow.values())),
               chk_keys=np.array(list(chk)), chk_vals=np.array([float(v) for v in chk.values()]), mod_name=names,
               **{f"cl_{q}": v[sel] for q, v in clq.items()},
               Y=Y[sel], ev=ev_a[sel], mod=mod_a[sel], name=names[mod_a[sel]], seed=seed_a[sel], chi2=chi2[sel], dof=dof[sel],
               k=k[sel], t_main=t[r, j][sel], a_main=a_main[sel], t0=t0[sel], a=np.where(v, a, 0.0)[sel], base=base[sel],
               db=db[sel], far=far[sel], db_clip=dbc[sel], nclip=(Y >= BM.OVERFLOW).sum(1)[sel], sig=sig[sel],
               mask=mask[sel], fine=fine[sel].astype(np.float32), tf=tf)
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE / f"fits_{rt}.npz", **res)
    log(f"[{rt}] {n_found} events, {n_wf} waveforms ({n_wf_seed} seeds), {int(sel.sum())} fits ({int(seed_a[sel].sum())} seeds; "
        f"BM time match {n_match}, seeds {n_match_seed}); {time.monotonic() - t_start:.0f} s", flush=True)


# ------------------------------------------------------------------ report --
PER_FIT_SKIP = ("mod_name", "tf", "flow_keys", "flow_vals", "chk_keys", "chk_vals")


def load(rt):
    z = np.load(CACHE / f"fits_{rt}.npz", allow_pickle=False)
    d = {q: z[q] for q in z.files}
    r = np.arange(d["k"].size)
    j = np.argmax(d["a"] == d["a_main"][:, None], axis=1)                 # the timed pulse
    d["dip"] = pre_rise_dip(d["Y"], d["base"] + d["db"], d["t0"][r, j], d["sig"])
    d["cat"] = classify(d["nclip"], d["k"], d["dip"], d["far"], d["a_main"])
    d["flow"] = dict(zip(d["flow_keys"].tolist(), d["flow_vals"].tolist()))
    d["chk"] = dict(zip(d["chk_keys"].tolist(), d["chk_vals"].tolist()))
    return d


def subset(d, mask):
    """The fits of d where mask (per fit) is set; run-level entries unchanged."""
    n = d["k"].size
    return {q: (v[mask] if isinstance(v, np.ndarray) and v.ndim and v.shape[0] == n and q not in PER_FIT_SKIP else v)
            for q, v in d.items()}


def samples(d, members):
    """(label, fits) per page set: the e-p seed pulses; with members also every PbWO4 member of the member clusters."""
    out = [("e-p seed pulses", subset(d, d["seed"]))]
    if members:
        ev = np.unique(d["ev"][~d["seed"]])
        out.append((f"all PbWO4 members of the first {ev.size} e-p clusters", subset(d, np.isin(d["ev"], ev))))
    return out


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
    ax.set_ylim(min(y.min(), b) - 0.05 * (top - b) - 2, top + 0.45 * (top - b) + 2)
    dev, cut = d["cl_dev"][i], d["cl_cut"][i]
    who = "seed" if d["seed"][i] else f"member of seed {d['mod_name'][d['cl_seed'][i]]}"
    txt = (f"{d['name'][i]} {who}  ev {d['ev'][i]}\n"
           f"E_cl={d['cl_e'][i]:.0f} MeV E'={d['cl_ep'][i]:.0f}  E_seed/E_cl={d['cl_e_seed'][i] / d['cl_er'][i]:.2f}\n"
           f"|E/E'-1|={abs(dev):.3f} <= {cut:.3f} {'ok' if abs(dev) <= cut else 'FAIL'}\n"
           f"t={d['t_main'][i]:.2f} ns  A={d['a_main'][i]:.0f} ADC  k={d['k'][i]}\n"
           f"chi2/dof={d['chi2'][i]:.2f} ({d['dof'][i]})" + (f"  [{CATS[d['cat'][i]]}]" if bad else ""))
    ax.text(0.02, 0.97, txt, transform=ax.transAxes, va="top", ha="left", fontsize=4.6, family="monospace")
    ax.tick_params(labelsize=5)


def cover_lines(data):
    lines = [f"Waveform-method time fit: chi2/dof of e-p PbWO4 seed pulses  ({STAMP})", ""]
    for rt, d in data.items():
        f, c = d["flow"], d["chk"]
        lines += [f"{LABEL[rt]}: run {d['run']} split {d['split']:05d} ({os.path.basename(str(d['evio']))}), {d['n_events']} events read",
                  f"   ep_mask cut flow (whole run): pool clusters {f['pool_clusters']} (not in the timing table {f['pool_unmatched']}) "
                  f"-> single {f['single']}",
                  f"   -> pool seed {f['pool_seed']} -> seed_e {f['seed_e']} -> module set {f['used_module']} -> window {f['window']} "
                  f"-> not Moller {f['not_moller']}",
                  f"   this split: {int(c['n_selected_split'])} selected, {int(c['n_joined'])} joined to the dump; checks: seed not a member "
                  f"{int(c['seed_not_member'])},",
                  f"   seed not the highest-energy member {int(c['seed_not_max'])}, window fail {int(c['window_fail'])}, Moller "
                  f"{int(c['moller'])}, non-PbWO4 seed {int(c['not_pwo4_seed'])}",
                  f"   elastic window: E' = {c['ep_lo']:.0f}-{c['ep_hi']:.0f} MeV over the seed angles, |E/E'-1| <= {c['cut']:.4f} "
                  f"-> E = {c['e_lo']:.0f}-{c['e_hi']:.0f} MeV",
                  f"   seed waveforms {int(d['n_wf_seed'])}: bad waveform {int(d['n_bad_wf_seed'])}, no in-window pulse "
                  f"{int(d['n_nohit_seed'])}, truncated {int(d['n_trunc_seed'])} -> {int(d['seed'].sum())} seed fits; time = BM "
                  f"scan h_t (< 1 ps) for {int(d['n_match_bm_seed'])}", f"   bank {d['bank']}", ""]
    lines += ["Selection (cluster_time e-p sample, ct_common.ep_mask, as red_time; kE = E_beam / 2239.51 MeV):",
              "  1 single cluster: exactly one cluster above 500 MeV x kE in the event (island clustering of the BM scan",
              "    hits, control time gate); 2 pool seed: PbWO4 seed, centre radius < 200 mm, not in rows/cols 15-20;",
              "  3 seed module energy >= 200 MeV x kE; 4 seed in the run type's elastic-window module set (BM report);",
              "  5 elastic window |E/E'(theta_seed) - 1| <= 2.5 s_ref, E = cluster energy after gains and position",
              "    correction, E' = elastic H2 energy at the seed-centre angle minus energy loss; 6 not Moller (|E - E_ee| < 3",
              "    sigma and |E - E'| > 2 sigma at the centroid angle is rejected); 7 RF edge for the event (timing table).",
              "  The pulse is the seed module (highest-energy member) of each selected cluster; E_seed/E_cl = raw seed",
              "  energy / raw cluster energy.",
              "Fit (energy_resolution_benchmark.py MF, the time of red_time / cluster_time):",
              "  three-stage matched filter + joint fit with the run type's per-module spline template s_m,",
              "  model = baseline + db + sum_k A_k s_m(t - t0_k), k <= 6 pulses, |db| <= 1 sigma; time = t0 + t50 of the",
              "  largest pulse with 100 < t < 200 ns.",
              "chi2 = sum over the fit windows (32 samples from 3 before each onset, unclipped) of (y - model)^2 / V,",
              "  V = sigma_ref^2 + 1/12 + (A shape_sigma(t) sqrt(a_band / max(A, 20)))^2 (per-file noise reference,",
              "  template shape scatter); dof = N_window - 2 k - 1 (A, t0 per pulse and db).  As pileup_rates.py.",
              f"Good: chi2/dof < {GOOD_LT:g}; bad: >= {GOOD_LT:g}.  Examples: up to {N_SAMPLE} good and {N_SAMPLE} bad drawn at random",
              f"  (numpy seed {SEED}).  Bad categories, first that applies: saturated (sample at 4095), pile-up (k >= 2),",
              f"  pre-rise dip (a sample of onset sample -2 .. +1 > {DIP_NSIG:g} sigma below the fitted baseline), baseline",
              f"  (30-sample baseline > 3 sigma from the per-file reference), low amplitude (A < {LOW_A:g} ADC), shape.",
              "Panels: black dots = samples in the fit windows (grey band), grey = outside; red = fit; blue dashed =",
              "  single pulses (k >= 2); green = fitted baseline; orange = fitted time."]
    return lines


def report(members=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    data = {rt: load(rt) for rt in RUNS if (CACHE / f"fits_{rt}.npz").exists()}
    if not data:
        sys.exit(f"[ERROR] no fit caches in {CACHE}; run `fit` first")
    pdf_path = HERE / f"wf_chi2_samples_ep_seed_{STAMP}{'_members' if members else ''}.pdf"
    md = [f"# Waveform-method time fit: chi2/dof of e-p PbWO4 seed pulses ({STAMP})", "",
          "Purpose: how well the matched-filter template fit that gives the PbWO4 hit time (BM scan, used by red_time and "
          "cluster_time) describes the e-p pulse proper, the seed module of each selected e-p cluster, per beam energy; good = "
          f"chi2/dof < 3.  Script `wf_chi2_samples.py` (definitions in its docstring); figures in `{pdf_path.name}`.  Errors: "
          "half-width of the Wilson 68 % interval; for 0 or all, the 68 % bound.", "",
          "Selection per split (ct_common.ep_mask; checks against the BM report dump):", "",
          "| energy | run / split | selected e-p clusters | elastic window E (MeV) | seed not member / not max / window fail / Moller | seed fits |",
          "|---|---|---|---|---|---|"]
    for rt, d in data.items():
        c = d["chk"]
        md.append(f"| {LABEL[rt]} | {d['run']} / {d['split']:05d} | {int(c['n_selected_split'])} | {c['e_lo']:.0f}-{c['e_hi']:.0f} "
                  f"(\\|E/E'-1\\| <= {c['cut']:.4f}) | {int(c['seed_not_member'])} / {int(c['seed_not_max'])} / "
                  f"{int(c['window_fail'])} / {int(c['moller'])} | {int(d['seed'].sum())} |")
    md += ["", "| energy | seed fits | good (chi2/dof < 3) | median chi2/dof | 90 % / 99 % quantile | > 10 | > 100 | bad | drawn good / bad |",
           "|---|---|---|---|---|---|---|---|---|"]
    cat_rows, amp_rows, flag_rows = [], [], []
    pct = lambda q: fmt(int(q.sum()), q.size)   # noqa: E731
    nx = lambda x, t: int((x > t).sum())   # noqa: E731
    with PdfPages(pdf_path) as pdf:
        fig = plt.figure(figsize=(8.5, 11))
        fig.text(0.04, 0.97, "\n".join(cover_lines(data)), va="top", ha="left", fontsize=6.3, family="monospace")
        pdf.savefig(fig)
        plt.close(fig)
        for rt, d0 in data.items():
            for si, (lab, d) in enumerate(samples(d0, members)):
                chi = d["chi2"]
                s = summary(chi)
                bad = chi >= GOOD_LT
                nb = int(bad.sum())
                cnt = np.bincount(d["cat"][bad], minlength=len(CATS))
                gi, bi = pick(chi, N_SAMPLE)
                cs = np.bincount(d["cat"][bi], minlength=len(CATS))
                fig, ax = plt.subplots(figsize=(8.5, 6))
                ctr = np.sqrt(CHI_EDGES[:-1] * CHI_EDGES[1:])
                ax.step(ctr, s["hist"], where="mid", color="k", label=f"{lab} (N={s['n']})")
                ax.axvline(GOOD_LT, color="C1", ls="--", lw=1, label=f"chi2/dof = {GOOD_LT:g}")
                ax.set_xscale("log")
                ax.set_yscale("log")
                ax.set_xlabel("chi2/dof (end bins hold under- and overflow)")
                ax.set_ylabel("fits per bin")
                ax.set_title(f"{LABEL[rt]}, run {d['run']} split {d['split']:05d}: chi2/dof of the waveform time fit, {lab}", fontsize=9)
                ax.legend(fontsize=7, loc="upper right")
                txt = (f"good (<{GOOD_LT:g}): {fmt(int((chi < GOOD_LT).sum()), s['n'])}\n"
                       f"median {s['median']:.2f}, q90 {s['q90']:.2f}, q99 {s['q99']:.1f}\n"
                       f">10: {fmt(nx(chi, 10.0), s['n'], 2)}\n>100: {fmt(nx(chi, 100.0), s['n'], 2)}\nbad {nb}:\n"
                       + "\n".join(f"  {c} {cnt[i]}" for i, c in enumerate(CATS)))
                ax.text(0.62, 0.80, txt, transform=ax.transAxes, va="top", fontsize=6.5, family="monospace")
                fig.tight_layout()
                pdf.savefig(fig)
                plt.close(fig)
                for kind, idx in (("good", gi), ("bad", bi)):
                    for p0 in range(0, max(len(idx), 1), 20):
                        fig, axs = plt.subplots(5, 4, figsize=(8.5, 11))
                        for a_, i in zip(axs.flat, idx[p0:p0 + 20]):
                            panel(a_, d, i, kind == "bad")
                        for a_ in axs.flat[len(idx[p0:p0 + 20]):]:
                            a_.axis("off")
                        if not len(idx):
                            axs.flat[0].text(0, 0.5, f"no {kind} fit in this sample", fontsize=9)
                        fig.suptitle(f"{LABEL[rt]} run {d['run']}, {lab}: {kind} fits (chi2/dof {'<' if kind == 'good' else '>='} "
                                     f"{GOOD_LT:g}), {min(p0 + 1, len(idx))}-{min(p0 + 20, len(idx))} of {len(idx)} drawn "
                                     f"({nb if kind == 'bad' else s['n'] - nb} exist); x: ns, y: ADC", fontsize=7.5)
                        fig.tight_layout(rect=(0, 0, 1, 0.98))
                        pdf.savefig(fig)
                        plt.close(fig)
                if si:
                    continue                                     # md tables: the seed sample only
                md.append(f"| {LABEL[rt]} | {s['n']} | {fmt(int((chi < GOOD_LT).sum()), s['n'])} | {s['median']:.2f} | "
                          f"{s['q90']:.2f} / {s['q99']:.1f} | {fmt(nx(chi, 10.0), s['n'], 2)} | {fmt(nx(chi, 100.0), s['n'], 2)} | "
                          f"{nb} | {len(gi)} / {len(bi)} |")
                amp_rows.append(f"| {LABEL[rt]} | " + " | ".join(
                    pct(chi[(d["a_main"] >= lo) & (d["a_main"] < hi)] < GOOD_LT)
                    + f" (N={int(((d['a_main'] >= lo) & (d['a_main'] < hi)).sum())})" for lo, hi in zip(A_BINS[:-1], A_BINS[1:])) + " |")
                flag_rows.append(f"| {LABEL[rt]} | " + " | ".join(f"{pct(f[~bad])} / {pct(f[bad])}" for f in (
                    d["dip"], d["db_clip"], d["a_main"] < LOW_A, d["k"] >= 2)) + " |")
                cat_rows.append(f"| {LABEL[rt]} | {nb} | " + " | ".join(f"{cnt[i]} ({fmt(cnt[i], nb)})" for i in range(len(CATS)))
                                + f" | {len(bi)}: " + ", ".join(f"{c} {cs[i]}" for i, c in enumerate(CATS)) + " |")
    md += ["", "Good fraction of the seed fits per amplitude bin of the timed pulse:", "",
           "| energy | " + " | ".join(f"A {lo:g}-{hi:g} ADC" for lo, hi in zip(A_BINS[:-1], A_BINS[1:])) + " |",
           "|---|" + "---|" * (len(A_BINS) - 1)] + amp_rows
    md += ["", "Flag rates among good and bad seed fits (flags not exclusive; dip: pre-rise dip, db clip: baseline offset at its "
           "1 sigma clip):", "", "| energy | dip good / bad | db clip good / bad | A < 50 ADC good / bad | k >= 2 good / bad |",
           "|---|---|---|---|---|"] + flag_rows
    md += ["", "Bad seed fits (chi2/dof >= 3) by category (first that applies: saturated, pile-up k >= 2, pre-rise dip, baseline, "
           "A < 50 ADC, shape), all bad fits and those drawn for the PDF:", "",
           "| energy | bad fits | " + " | ".join(CATS) + " | drawn |", "|---|---|" + "---|" * len(CATS) + "---|"] + cat_rows
    md_path = HERE / f"results_{STAMP}.md"
    old = md_path.read_text() if md_path.exists() else ""
    keep = old[old.index("## Observations"):] if "## Observations" in old else ""   # hand-written sections survive a rerun
    md_path.write_text("\n".join(md) + "\n" + ("\n" + keep if keep else ""))
    print(f"[report] {pdf_path} ({pdf_path.stat().st_size / 1e6:.2f} MB), {md_path}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    f = sp.add_parser("fit")
    f.add_argument("rts", nargs="*", default=list(RUNS))
    r = sp.add_parser("report")
    r.add_argument("--members", action="store_true", help="also the page sets of all PbWO4 members of the member clusters")
    a = ap.parse_args()
    if a.cmd == "fit":
        for rt in a.rts:
            fit(rt)
    else:
        report(a.members)


if __name__ == "__main__":
    main()
