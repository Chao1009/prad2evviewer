#!/usr/bin/env python3
"""linearity_exo_flags.py -- exotic flags f1-f5 + exclusive category for every row of the linearity data cache (2026-11-19).

    export PRAD2_DATABASE_DIR=<database>; python3 linearity_exo_flags.py build [--jobs 8] [--rt <run type>]
    python3 linearity_exo_flags.py check          # cross-check against the stored full-scan flags (exotic_full/run_*_s*.npz) and print category fractions

Per row of cache/data_<rt>.npz the quantities of pileup_rates.exotic_vars are computed from the cached waveform and fit (k, a, t, ped_fit, nclip, trunc, sig_ref, b_ref); w50 by shape_vars (the template
FWHM ratio needs no component).  Only the rows the stretch fit needs (k >= 1 and (k >= 3 or w50 > 1.5)) are refitted with pileup_rates.fit (the call of production_chain) to get their components
'comp'; their k, a, t are compared with the cached values (mismatch fraction printed) and the refit values are used for these rows.  The flags are those of exotic_p4_module_rates.flags_of with the
uniform thresholds (D1 8, T1 -5, W2 3, LAM 2): raw f1..f5 (f2 / f5 in the exclusive-definition form of flags_of) and cat = exclusive category (priority f4 > f5 > f1 > f2 > f3, 0 = none).
Output cache/exo_<rt>.npz, row-for-row aligned with data_<rt>.npz: f1..f5, cat, w50, ex_db, ex_tail, ex_dclip, ex_esec, ex_chi2s, ex_chi2k, ex_nm.  load_exo(rt) returns it as a dict.
"""
from __future__ import annotations

import sys
import time
import argparse
import multiprocessing as mp
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import linearity_common as lc                            # noqa: E402  (sets the PILEUP_* defaults, sys.path of pileup_rates / exotic_events)
import numpy as np                                       # noqa: E402

CHUNK = 4000
UNI = dict(db=8.0, tail=-5.0, w50=3.0, lam=2.0)
_D, _S, _G = {}, {}, {}


def load_exo(rt):
    """dict of arrays of cache/exo_<rt>.npz (aligned with cache/data_<rt>.npz)."""
    return lc.load_cache("exo", rt)


def _setup(rt, run):
    pr = lc.pr_module()
    if rt not in _S:
        _S[rt] = lc.rt_setup(rt, lc.RT_RUNS[rt][0])
    S = _S[rt]
    if (rt, run) not in _G:
        _G[(rt, run)] = (pr.run_config(run), None)
        cfg = _G[(rt, run)][0]
        _G[(rt, run)] = (cfg, pr.module_gain(cfg, rt, S["names"]))
    return S, _G[(rt, run)]


def work(task):
    """Rows [i0, i1) (one run) of data_<rt>: dict of arrays."""
    rt, i0, i1 = task
    pr = lc.pr_module()
    import exotic_p4_module_rates as p4
    d = _D[rt]
    sl = slice(i0, i1)
    run = int(d["run"][i0])
    S, (cfg, gain_all) = _setup(rt, run)
    Y = d["wf"][sl]
    n = Y.shape[0]
    mi = d["midx"][sl].astype(np.int64)
    m = S["bank"].row[mi]
    k = d["k"][sl].astype(np.int64)
    a = d["a"][sl].astype(np.float64)
    t = d["t"][sl].astype(np.float64)
    sig, bref = d["sig_ref"][sl], d["b_ref"][sl]
    f = dict(k=k, a=a, t=t, ped=d["ped_fit"][sl].astype(np.float64), nclip=d["nclip"][sl].astype(np.int64), trunc_main=d["trunc"][sl].astype(bool), comp=np.zeros((n, pr.KMAX, Y.shape[1])))
    w50, _ = pr.shape_vars(Y, f["ped"], m, f, S["bank"])
    sub = np.nonzero((k >= 1) & ((k >= pr.EX_STRETCH_K) | (w50 > pr.EX_STRETCH_W50)))[0]
    mism, mism_k = np.zeros(n, bool), 0
    if sub.size:
        r = pr.fit(S["mf"], Y[sub], m[sub], sig[sub].astype(np.float32), bref[sub].astype(np.float32))
        with np.errstate(invalid="ignore"):
            ksame = r["k"] == k[sub]
            close = (np.nan_to_num(np.abs(r["a"] - a[sub]).max(1), nan=1e9) <= 5e-3 * np.maximum(a[sub].max(1), 1.0)) & (np.nan_to_num(np.abs(r["t"] - t[sub]), nan=0.0).max(1) <= 0.5)
        same = ksame & close
        mism_k = int((~ksame).sum())
        mism[sub] = ~same
        for q in ("k", "a", "t", "ped", "comp", "nclip", "trunc_main"):
            f[q][sub] = r[q]
    ev = pr.exotic_vars(S["mf"], Y, m, f, bref, sig, gain_all[mi], cfg["beam"], w50)
    c = dict(db=ev["ex_db"], tail=ev["ex_tail"], w50=w50, trunc=f["trunc_main"], nclip=f["nclip"], k=f["k"], nm=ev["ex_nm"], c2s=ev["ex_chi2s"], c2k=ev["ex_chi2k"], s4=ev["ex_f4"])
    F = p4.flags_of(c, UNI)
    return dict(i0=i0, n_sub=int(sub.size), n_mism=int(mism.sum()), n_mism_k=mism_k, nopt=int(np.isfinite(gain_all[mi]).sum()),
                out=dict(f1=F[1], f2=F[2], f3=F[3], f4=F[4], f5=F[5], cat=F["cat"], w50=w50.astype(np.float32), ex_db=ev["ex_db"].astype(np.float32), ex_tail=ev["ex_tail"].astype(np.float32),
                         ex_dclip=ev["ex_dclip"].astype(np.float32), ex_esec=ev["ex_esec"].astype(np.float32), ex_chi2s=ev["ex_chi2s"].astype(np.float32),
                         ex_chi2k=ev["ex_chi2k"].astype(np.float32), ex_nm=ev["ex_nm"].astype(np.int16)))


def build(jobs, rts):
    for rt in rts:
        t0 = time.time()
        d = lc.load_cache("data", rt)
        _D[rt] = d
        run = d["run"]
        edges = np.r_[0, np.nonzero(run[1:] != run[:-1])[0] + 1, run.size]
        tasks = [(rt, i, min(i + CHUNK, e)) for s, e in zip(edges[:-1], edges[1:]) for i in range(s, e, CHUNK)]
        with mp.get_context("fork").Pool(jobs) as pool:
            res = pool.map(work, tasks, chunksize=1)
        res.sort(key=lambda r: r["i0"])
        out = {q: np.concatenate([r["out"][q] for r in res]) for q in res[0]["out"]}
        np.savez_compressed(lc.CACHE / f"exo_{rt}.npz", **out)
        ns, nm, nk = sum(r["n_sub"] for r in res), sum(r["n_mism"] for r in res), sum(r["n_mism_k"] for r in res)
        print(f"[exo] {rt}: {run.size} rows, {ns} refitted ({ns / run.size:.3f}), refit k differs {nk} ({nk / max(ns, 1):.3f}), k/a/t beyond (0.5% a, 0.5 ns) {nm} ({nm / max(ns, 1):.3f}), {time.time() - t0:.0f} s", flush=True)
        _D.pop(rt)


def fractions():
    for rt in lc.RTS:
        if not (lc.CACHE / f"exo_{rt}.npz").exists():
            continue
        e = load_exo(rt)
        w = lc.row_weights(rt)
        cat = e["cat"]
        fu = [(cat == i).mean() for i in range(6)]
        fw = [w[cat == i].sum() / w.sum() for i in range(6)]
        print(f"[cat] {rt:15s} unweighted " + " ".join(f"c{i} {x * 100:6.2f}%" for i, x in enumerate(fu)))
        print(f"[cat] {'':15s} weighted   " + " ".join(f"c{i} {x * 100:6.2f}%" for i, x in enumerate(fw)))


def check():
    """Rows of the cache whose (run, event number, module) are in the stored full-scan npz files: agreement of the stored ch_ex_* flags and quantities with the cache-built ones."""
    import glob
    import exotic_p4_module_rates as p4
    tot = {}
    for rt in lc.RTS:
        d, e = lc.load_cache("data", rt), load_exo(rt)
        for run in sorted(set(d["run"].tolist())):
            files = sorted(glob.glob(str(lc.PYDIR / "output" / "pileup_rates" / "exotic_full" / f"run_{run}_s*.npz")))
            if not files:
                continue
            rows = np.nonzero(d["run"] == run)[0]
            key = dict(zip((d["evn"][rows].astype(np.int64) * 4096 + d["midx"][rows]).tolist(), rows.tolist()))
            for fn in files:
                z = np.load(fn)
                ev = z["ev_number"][z["ch_ev"].astype(np.int64)].astype(np.int64)
                mi = z["ch_midx"].astype(np.int64)
                kk = ev * 4096 + mi
                hit = [(i, key[x]) for i, x in enumerate(kk.tolist()) if x in key]
                if not hit:
                    continue
                si, ci = (np.array(x) for x in zip(*hit))
                s4 = z["ch_ex_f4"][si].astype(bool)
                scl = z["ch_nclip"][si].astype(np.int64)
                s5 = (scl >= 1) & ~s4
                sk, strunc = z["ch_k"][si], z["ch_trunc_main"][si].astype(bool)
                # stored f2 is the raw w50 > 3; exclusive form as flags_of
                s2 = z["ch_ex_f2"][si].astype(bool) & p4.f2_eligible(strunc, scl) & ~s4 & ~s5
                st = dict(f1=z["ch_ex_f1"][si].astype(bool), f2=s2, f3=z["ch_ex_f3"][si].astype(bool), f4=s4, f5=s5)
                q = tot.setdefault("n", [0])
                q[0] += si.size
                for name, v in st.items():
                    tt = tot.setdefault(name, [0, 0, 0, 0])      # n, agree, stored-only, cache-only
                    mine = e[name][ci]
                    tt[0] += si.size
                    tt[1] += int((v == mine).sum())
                    tt[2] += int((v & ~mine).sum())
                    tt[3] += int((~v & mine).sum())
                for name, sv, mv in (("k", sk, d["k"][ci]), ):
                    tt = tot.setdefault("k_eq", [0, 0])
                    tt[0] += si.size
                    tt[1] += int((sv == mv).sum())
                for name, sv, mv in (("ex_db", z["ch_ex_db"][si], e["ex_db"][ci]), ("ex_tail", z["ch_ex_tail"][si], e["ex_tail"][ci]), ("w50", z["ch_w50"][si], e["w50"][ci]),
                                     ("ex_esec", z["ch_ex_esec"][si], e["ex_esec"][ci])):
                    ok = np.isfinite(sv) & np.isfinite(mv)
                    tt = tot.setdefault(name, [0, 0, 0.0])
                    tt[0] += int(ok.sum())
                    tt[1] += int((np.abs(sv - mv)[ok] < 1e-2 * np.maximum(np.abs(sv[ok]), 1.0)).sum())
                    tt[2] = max(tt[2], float(np.abs(sv - mv)[ok].max()) if ok.any() else 0.0)
    if "n" not in tot:
        print("[check] no overlap of cached (run, evn, midx) with the stored full-scan npz files")
        return
    print(f"[check] overlapping rows: {tot['n'][0]}")
    for name in ("f1", "f2", "f3", "f4", "f5"):
        n, ag, so, co = tot[name]
        print(f"[check] {name}: n {n} agree {ag} ({ag / n:.4f}) stored-only {so} cache-only {co}")
    print(f"[check] k equal: {tot['k_eq'][1]}/{tot['k_eq'][0]}")
    for name in ("ex_db", "ex_tail", "w50", "ex_esec"):
        n, ag, mx = tot[name]
        print(f"[check] {name}: finite pairs {n}, within 1% {ag / max(n, 1):.4f}, max abs diff {mx:.3g}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["build", "check"])
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--rt", default=None)
    a = ap.parse_args()
    if a.cmd == "build":
        build(a.jobs, [a.rt] if a.rt else lc.RTS)
        fractions()
    else:
        fractions()
        check()


if __name__ == "__main__":
    main()
