#!/usr/bin/env python3
"""linearity_common.py -- shared pieces of the raw-peak vs fitted-integral linearity study (S1-S3, 2026-11-19).

    source setup_env.sh
    python3 waveform_analysis/pileup_analysis/linearity/linearity_common.py extract [--jobs 8]      # builds linearity/cache/*.npz (a few minutes)

Question: page (a) of integral_vs_rawsum_full_all_20261117.pdf (raw peak vs fitted integral A I_m) bends up at low integral.  Tools shared by the stage scripts:
  rt_setup(rt, run)      bank, MF, I_m, sigma_ref / b_ref of a run of the rawsum sample (PbWO4 only)
  raw_peak(Y)            raw peak = max over the whole 100-sample record of (sample - pipeline pedestal), pedestal = pileup_rates.pedestal (clipped mean of the first 30 samples)
  production_chain(...)  the pileup_rates.scan.flush chain on records Y (bad flag, 8 ADC precut, fit, A_main >= 10 ADC keep)
  cache files            data_<rt>.npz  stratified sample of kept PbWO4 rows of the rawsum npz with waveforms (EVIO decode-only re-read) and raw peak
                         rec_<rt>.npz   every PbWO4 record read out in randomly chosen events (all channels the DAQ sent, kept or not) with waveforms
                         noise_<rt>.npz first 30 samples (pedestal region) of records, up to NOISE_PER_MOD per module
                         rec_24578.npz  PbWO4 records of the random-trigger run 24578
Run types use the first two non-excluded runs of the rawsum sample (RT_RUNS); run 24937 is excluded.  Only default fit settings are used (the PILEUP_* switches are forced to their defaults).
Findings that shape the stage designs (measured here): the DAQ is zero-suppressed (daq_config fadc250_waveform.firmware: TET = 10 ADC above the per-channel pedestal, NSAT = 4 consecutive
samples, NPED = 3) so every record in the data already has a raw peak >~ 10 ADC; no unbiased pulse-free 100-sample record exists; the first 30 samples of a record are unbiased noise.
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
for _v in ("PILEUP_MONO_EDGE", "PILEUP_NOISE_FLAG", "PILEUP_RAWSUM", "PILEUP_EXOTIC", "PILEUP_BASE_SLOPE", "PILEUP_CLIP_SINGLE"):
    os.environ[_v] = "0"
os.environ["PILEUP_SHAPE_SCALE"] = "1"

import sys
import time
import argparse
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
PA = HERE.parent
PYDIR = HERE.parent.parent.parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(PA))
sys.path.insert(0, str(PA / "exotic_events"))
import numpy as np                                      # noqa: E402

CACHE = HERE / "cache"
SAMPLE_DIR = PYDIR / "output" / "pileup_rates" / "rawsum_sample"
EVIO_DIR = "/Users/L00338853/work/PRad/data/evio"
RTS = ["0p73GeV_H2", "2p24GeV_H2", "3p49GeV_H2", "2p24GeV_Ta_X17"]
RT_LABEL = {"0p73GeV_H2": "0.73 GeV H2", "2p24GeV_H2": "2.24 GeV H2", "3p49GeV_H2": "3.49 GeV H2", "2p24GeV_Ta_X17": "2.24 GeV Ta X17"}
RT_RUNS = {"0p73GeV_H2": [24590, 24603], "2p24GeV_H2": [25228, 25257], "3p49GeV_H2": [24698, 24911], "2p24GeV_Ta_X17": [25800, 26138]}
EXCLUDE_RUNS = frozenset({24937})
NS, DT = 100, 4.0
KEEP_ADC, PRECUT_ADC = 10.0, 8.0                         # pileup_rates.KEEP_ADC / PRECUT_ADC
EDGES = np.geomspace(40.0, 3e4, 29)                      # integral strata (A I_m, ADC x samples) of the stratified data sample
CAP_K1, CAP_K2 = 6000, 1500                              # rows per (class, stratum) and file: class 1 = k == 1, no overflow, main fit window complete; class 2 = the rest
N_RAND_EV = 6000                                         # randomly chosen events per file whose every PbWO4 record is stored (rec_<rt>)
NOISE_PER_MOD, NOISE_FRAC = 400, 0.05                    # pedestal-region reservoir per module and run type; keep probability of a record
SEED = 20261119
RUN_24578, N_SPLIT_24578 = 24578, 10


def pr_module():
    import pileup_rates as pr
    return pr


def rt_setup(rt, run):
    """dict(names, pwo4, bank, mf, im, sig_ref, b_ref, npz) for one run of the rawsum sample.  sig_ref / b_ref: median over the file's splits of mod_sig_ref / nanmedian of mod_b_ref
    (most PbWO4 modules have < 20 reference waveforms and so carry the median sigma_ref of the others, b_ref NaN)."""
    pr = pr_module()
    from integral_vs_rawsum import load_iint
    z = np.load(SAMPLE_DIR / f"run_{run}.npz")
    names, pw = z["mod_name"], z["mod_pwo4"]
    bank = pr.Bank(pr.BANK_ROOT / rt / f"templates_{rt}.npz", names, pw)
    mf = pr.MF(bank)
    im = load_iint(names, pw, rt)[0]
    with np.errstate(all="ignore"):
        sig = np.median(z["mod_sig_ref"], axis=0)
        b = np.nanmedian(z["mod_b_ref"], axis=0)
    return dict(names=names, pwo4=pw, bank=bank, mf=mf, im=im, sig_ref=sig.astype(np.float32), b_ref=b.astype(np.float32), npz=z)


def raw_peak(Y):
    """(raw peak, argmax, pipeline pedestal) of records Y [n, ns]: max(Y - ped) over all samples."""
    pr = pr_module()
    ped = pr.pedestal(Y)
    y = Y.astype(np.float32) - ped[:, None]
    return y.max(axis=1).astype(np.float64), y.argmax(axis=1), ped


def production_chain(S, Y, mi, sig_ref=None, b_ref=None):
    """pileup_rates.scan.flush on records Y [n, ns] of modules mi (setup S of rt_setup): bad waveform removal, raw (max - median of the first 30) >= 8 ADC precut, the default fit,
    kept = A_main >= 10 ADC.  Returns dict over the n rows: fitted (precut passed), kept, bad, k, a [n, 6], t [n, 6], ped (fitted baseline), chi2, trunc_main, nclip.  Rows not fitted carry k = 0."""
    pr = pr_module()
    sig_ref = S["sig_ref"][mi] if sig_ref is None else sig_ref
    b_ref = S["b_ref"][mi] if b_ref is None else b_ref
    n = Y.shape[0]
    out = dict(bad=pr.bad_waveform(Y), fitted=np.zeros(n, bool), kept=np.zeros(n, bool), k=np.zeros(n, np.int64), a=np.zeros((n, pr.KMAX)), t=np.full((n, pr.KMAX), np.nan),
               ped=np.full(n, np.nan), chi2=np.full(n, np.nan), trunc_main=np.zeros(n, bool), nclip=np.zeros(n, np.int64))
    med = np.median(Y[:, :pr.PED_NSAMPLES], axis=1)
    s = np.nonzero(~out["bad"] & (Y.max(axis=1) - med >= PRECUT_ADC))[0]
    if s.size == 0:
        return out
    f = pr.fit(S["mf"], Y[s], S["bank"].row[mi[s]], sig_ref[s].astype(np.float32), b_ref[s].astype(np.float32))
    out["fitted"][s] = True
    for key in ("k", "a", "t", "ped", "chi2", "trunc_main", "nclip"):
        out[key][s] = f[key]
    out["kept"][s] = f["a"].max(axis=1) >= KEEP_ADC
    return out


# ------------------------------------------------------------------------------------------------------------ EVIO re-read
def get_ctx(run):
    import exotic_p1_quantities as p1
    pr = pr_module()
    if run == RUN_24578:
        pr.RUN_TYPE_OF.setdefault(RUN_24578, "0p73GeV_H2")      # in memory only, as random_trigger_study.RUN_TYPE_EXTRA
    return p1.get_ctx(run)


def read_events(ctx, run, splits, want=None, evio_dir=EVIO_DIR):
    """Yield (event number, trigger bits, [(module index, samples uint16)]) of the physics events of the given splits; only the event numbers in `want` (a set) when it is not None
    (info() is read for every event, decode_event only for the wanted ones)."""
    from prad2py import dec
    left = None if want is None else set(want)
    for s in splits:
        if left is not None and not left:
            break
        ch = ctx.open(str(Path(evio_dir) / f"prad_{run:06d}.evio.{int(s):05d}"))
        while (left is None or left) and ch.read() == dec.Status.success:
            if not ch.scan() or ch.get_event_type() != dec.EventType.Physics:
                continue
            for i in range(ch.get_n_events()):
                ch.select_event(i)
                en = int(ch.info().event_number)
                if left is not None:
                    if en not in left:
                        continue
                    left.discard(en)
                d = ch.decode_event(i, with_ssp=False)
                if not d["ok"]:
                    continue
                yield en, int(d["event"].info.trigger_bits), ctx.channels(d["event"])
        ch.close()


# ------------------------------------------------------------------------------------------------------------ extraction
def extract_file(task):
    """One rawsum npz: stratified kept-row sample + random-event records + pedestal-region reservoir.  Returns a dict of arrays."""
    rt, run = task
    t_start = time.time()
    S = rt_setup(rt, run)
    z, im = S["npz"], S["im"]
    rng = np.random.default_rng(SEED + run)
    mi = z["ch_midx"].astype(np.int64)
    k = z["ch_k"].astype(np.int64)
    a = z["ch_a"].astype(np.float64)
    t = z["ch_t"].astype(np.float64)
    ar = np.arange(k.size)
    main = np.argmax(np.where(np.arange(a.shape[1])[None, :] < k[:, None], a, -1.0), axis=1)
    amain = a[ar, main]
    integ = amain * im[mi]
    pw = S["pwo4"][mi]
    clean = (k == 1) & (z["ch_nclip"] == 0) & ~z["ch_trunc_main"].astype(bool)
    cand = pw & (k >= 1) & (amain >= KEEP_ADC)
    stratum = np.clip(np.searchsorted(EDGES, integ, side="right") - 1, 0, EDGES.size - 2)
    tot = np.zeros((2, EDGES.size - 1), np.int64)
    pick = []
    for c, (m, cap) in enumerate(((cand & clean, CAP_K1), (cand & ~clean, CAP_K2))):
        for b in range(EDGES.size - 1):
            ix = np.nonzero(m & (stratum == b))[0]
            tot[c, b] = ix.size
            pick.append(ix if ix.size <= cap else rng.choice(ix, cap, replace=False))
    rows = np.sort(np.concatenate(pick))
    evn_all = z["ev_number"]
    evn_row = evn_all[z["ch_ev"].astype(np.int64)]
    rand_ev = rng.choice(evn_all, min(N_RAND_EV, evn_all.size), replace=False)
    want_rows = {}
    for r in rows.tolist():
        want_rows.setdefault(int(evn_row[r]), {})[int(mi[r])] = r
    want = set(want_rows) | set(int(e) for e in rand_ev)
    rand_set = set(int(e) for e in rand_ev)
    # kept-row lookup for the random-event records: (event number, module) -> row
    key_all = evn_row[cand].astype(np.int64) * 4096 + mi[cand]
    row_of_key = dict(zip(key_all.tolist(), np.nonzero(cand)[0].tolist()))
    ctx = get_ctx(run)
    wf_rows = np.zeros((rows.size, NS), np.int16)
    got = np.zeros(rows.size, bool)
    pos = {int(r): i for i, r in enumerate(rows)}
    rec_wf, rec_mi, rec_ev, rec_row = [], [], [], []
    noise_x, noise_m, noise_n = [], [], np.zeros(S["names"].size, np.int64)
    for en, bits, chs in read_events(ctx, run, z["splits"], want):
        for m, y in chs:
            if not S["pwo4"][m]:
                continue
            r = want_rows.get(en, {}).get(m)
            if r is not None:
                wf_rows[pos[r]] = y
                got[pos[r]] = True
            if en in rand_set:
                rec_wf.append(y), rec_mi.append(m), rec_ev.append(en), rec_row.append(row_of_key.get(en * 4096 + m, -1))
            if noise_n[m] < NOISE_PER_MOD and rng.random() < NOISE_FRAC:
                noise_x.append(y[:30])
                noise_m.append(m)
                noise_n[m] += 1
    rows, wf_rows = rows[got], wf_rows[got]
    raw, rawarg, pedp = raw_peak(wf_rows)
    rr = np.array(rec_row, np.int64)
    out = dict(
        data=dict(run=np.full(rows.size, run, np.int32), midx=mi[rows].astype(np.int16), evn=evn_row[rows], k=k[rows].astype(np.int8), nclip=z["ch_nclip"][rows], trunc=z["ch_trunc_main"][rows],
                  a=a[rows].astype(np.float32), t=t[rows].astype(np.float32), chi2=z["ch_chi2"][rows], ped_fit=z["ch_ped"][rows], amain=amain[rows], tmain=t[ar, main][rows].astype(np.float32),
                  im=im[mi[rows]].astype(np.float32), integral=integ[rows], clean=clean[rows], stratum=stratum[rows].astype(np.int16), wf=wf_rows, raw=raw.astype(np.float32),
                  rawarg=rawarg.astype(np.int16), ped_pipe=pedp, sig_ref=S["sig_ref"][mi[rows]], b_ref=S["b_ref"][mi[rows]]),
        rec=dict(run=np.full(len(rec_mi), run, np.int32), midx=np.array(rec_mi, np.int16), evn=np.array(rec_ev, np.int64), wf=np.array(rec_wf, np.int16).reshape(-1, NS),
                 kept=rr >= 0, k=np.where(rr >= 0, k[np.maximum(rr, 0)], 0).astype(np.int8), amain=np.where(rr >= 0, amain[np.maximum(rr, 0)], 0.0).astype(np.float32),
                 im=im[np.array(rec_mi, np.int64)].astype(np.float32), sig_ref=S["sig_ref"][np.array(rec_mi, np.int64)], b_ref=S["b_ref"][np.array(rec_mi, np.int64)]),
        noise=dict(run=np.full(len(noise_m), run, np.int32), midx=np.array(noise_m, np.int16), x=np.array(noise_x, np.int16).reshape(-1, 30)),
        strata=dict(tot=tot, n_rows_total=np.array([cand.sum()]), n_pwo4_kept=np.array([int((pw & (k >= 1)).sum())])),
        meta=dict(run=run, rt=rt, wall=time.time() - t_start, n_sample=int(rows.size), n_missing=int((~got).sum()), n_rec=len(rec_mi)))
    print(f"[extract] {rt} run {run}: {rows.size} rows ({(~got).sum()} not re-read), {len(rec_mi)} random-event records, {len(noise_m)} noise segments, {out['meta']['wall']:.0f} s", flush=True)
    return out


def extract_24578(task):
    """PbWO4 records of the random-trigger run 24578 (first N_SPLIT_24578 splits found): every record of every event, trigger class by the trigger bits."""
    import glob
    files = sorted(glob.glob(str(Path(EVIO_DIR) / f"prad_{RUN_24578:06d}.evio.*")))[:N_SPLIT_24578]
    splits = [int(f.rsplit(".", 1)[1]) for f in files]
    t_start = time.time()
    ctx = get_ctx(RUN_24578)
    pw = ctx.pwo4
    wf, mi, ev, bits_l = [], [], [], []
    n_ev = 0
    n_ev_cls = {}
    for en, bits, chs in read_events(ctx, RUN_24578, splits, None):
        n_ev += 1
        n_ev_cls[bits] = n_ev_cls.get(bits, 0) + 1
        for m, y in chs:
            if pw[m]:
                wf.append(y), mi.append(m), ev.append(en), bits_l.append(bits)
    out = dict(rec=dict(midx=np.array(mi, np.int16), evn=np.array(ev, np.int64), bits=np.array(bits_l, np.int32), wf=np.array(wf, np.int16).reshape(-1, NS)),
               meta=dict(splits=splits, n_events=n_ev, n_events_by_bits={int(b): int(c) for b, c in n_ev_cls.items()}, wall=time.time() - t_start))
    print(f"[extract] run 24578: {n_ev} events, {len(mi)} PbWO4 records, classes {n_ev_cls}, {out['meta']['wall']:.0f} s", flush=True)
    return out


def _work(task):
    return extract_24578(task) if task[0] == "24578" else extract_file(task)


def merge(parts):
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def extract_all(jobs=8):
    CACHE.mkdir(exist_ok=True)
    tasks = [("24578", None)] + [(rt, run) for rt in RTS for run in RT_RUNS[rt]]
    with mp.get_context("fork").Pool(jobs) as pool:
        res = pool.map(_work, tasks, chunksize=1)
    for rt in RTS:
        mine = [r for r, t in zip(res, tasks) if t[0] == rt]
        for name in ("data", "rec", "noise"):
            np.savez_compressed(CACHE / f"{name}_{rt}.npz", **merge([r[name] for r in mine]))
        np.savez_compressed(CACHE / f"strata_{rt}.npz", edges=EDGES, runs=np.array([r["meta"]["run"] for r in mine]), tot=np.stack([r["strata"]["tot"] for r in mine]),
                            n_kept_pwo4=np.array([r["strata"]["n_pwo4_kept"][0] for r in mine]))
    r = res[0]
    np.savez_compressed(CACHE / "rec_24578.npz", **r["rec"], splits=np.array(r["meta"]["splits"]), n_events=r["meta"]["n_events"])
    print("[extract] done", {rt: sum(x["meta"]["n_sample"] for x, t in zip(res, tasks) if t[0] == rt) for rt in RTS})


def load_cache(name, rt=None):
    """dict of arrays of cache/<name>[_<rt>].npz."""
    z = np.load(CACHE / (f"{name}_{rt}.npz" if rt else f"{name}.npz"))
    return {k: z[k] for k in z.files}


# ------------------------------------------------------------------------------------------------------------ statistics helpers
def median_err(x, nboot=200, seed=1):
    """(median, bootstrap standard error of the median) of x; (nan, nan) for an empty x."""
    x = np.asarray(x, dtype=np.float64)
    if x.size == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    if x.size > 20000:                                   # large n: the asymptotic error 1.2533 sigma_MAD / sqrt(n) is as good and cheap
        sg = 1.4826 * np.median(np.abs(x - np.median(x)))
        return float(np.median(x)), float(1.2533 * sg / np.sqrt(x.size))
    bs = np.median(x[rng.integers(0, x.size, (nboot, x.size))], axis=1)
    return float(np.median(x)), float(bs.std())


def binned_median(x, y, edges, min_n=20):
    """Per bin of x (edges): dict of arrays n, xmed, med, err (bootstrap error of the median), q16, q84 of y; med / err / q nan below min_n entries."""
    n = edges.size - 1
    out = {k: np.full(n, np.nan) for k in ("xmed", "med", "err", "q16", "q84")}
    out["n"] = np.zeros(n, np.int64)
    ib = np.clip(np.searchsorted(edges, x, side="right") - 1, -1, n)
    for b in range(n):
        v = y[ib == b]
        out["n"][b] = v.size
        if v.size >= min_n:
            out["xmed"][b] = np.median(x[ib == b])
            out["med"][b], out["err"][b] = median_err(v)
            out["q16"][b], out["q84"][b] = np.percentile(v, [16, 84])
    return out


def row_weights(rt, d=None):
    """Weights of the stratified data sample of run type rt (cache data_<rt>): population rows represented by each sampled row = (rows of its class and integral stratum in the rawsum
    npz files) / (sampled rows of that class and stratum).  Use for population-level 2D densities; per-stratum medians need no weights."""
    d = load_cache("data", rt) if d is None else d
    tot = np.load(CACHE / f"strata_{rt}.npz")["tot"].sum(axis=0)          # [2, nbin]
    c = (~d["clean"]).astype(int)
    cnt = np.zeros_like(tot)
    np.add.at(cnt, (c, d["stratum"].astype(int)), 1)
    return tot[c, d["stratum"].astype(int)] / np.maximum(cnt[c, d["stratum"].astype(int)], 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["extract"])
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    if a.cmd == "extract":
        extract_all(a.jobs)


if __name__ == "__main__":
    main()
