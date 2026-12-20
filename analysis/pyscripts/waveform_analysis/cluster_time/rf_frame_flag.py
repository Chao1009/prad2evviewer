#!/usr/bin/env python3
"""rf_frame_flag.py -- flag EVIO splits whose HyCal-vs-RF phase has more than one state (run 24386: two states P/3 apart).

phi = fold(t_seed - t_RF, P) of the elastic single-cluster sample of ct_common.residuals (all single-cluster events, NOT e-p only, so
low-statistics splits still get a verdict), recentred per module by the RUN-level circular mean (as ct_split_dtrf), pooled over the modules
of one split, and tested with ts_common.discreteness (wrapped Gaussian mixtures k = 1..3, BIC).

CRITERION (constants below).  flag = 'multistate' when the split has N >= N_MIN clusters and discreteness returns k >= 2 states, which needs
BIC(1) - BIC(k) >= DBIC_MIN, every state weight >= MIN_WEIGHT and every pair of states >= MIN_SEP_NS apart (ts_common applies the
separation floor max(0.5 ns, 2 sigma_narrow); it is re-checked here).  'insufficient' when N < N_MIN; else 'ok'.
Why 0.5 ns: the single-state timing width is ~0.1-0.2 ns, so 0.5 ns is >2.5 sigma and still well below the P/3 = 1.34 ns of run 24386; the
upper end is P/2 = 2.0 ns (the maximum distance on the RF circle), so anything from P/3 to P/2 fires.  The test is not tuned to 24386.

Per-event tag: state index 0 = lowest peak ... k-1 = highest, assigned by the valley (minimum of the 0.02 ns histogram smoothed by 0.1 ns) between
adjacent peaks, in the split's recentred frame.  Peaks straddling the +-P/2 wrap of that frame are not handled (they are centred on the pooled circular
mean, so the P/3 pair sits at about +-0.67 ns).  Events outside the sample (multi-cluster, k_seed != 1, low energy) have no state (-1).

python3 rf_frame_flag.py --all       # all runs: output/cluster_time/rf_frame_flags/<run>.npz + rf_frame_flags_<stamp>.tsv
python3 rf_frame_flag.py --runs 24386
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ct_common as K
from ct_common import flags_path

C = K.C
P = K.P_MEAS
N_MIN = 200            # clusters per split
DBIC_MIN = 10.0        # BIC(1) - BIC(k)
MIN_WEIGHT = 0.05      # minor state weight
MIN_SEP_NS = 0.5       # state separation, ns
KMAX = 3               # discreteness fits k = 1..3
TSV = os.path.join(K.HERE, f"rf_frame_flags_{K.STAMP}.tsv")


def _valley_cuts(x, centres, bw=0.02, sm=0.1):
    """Valley positions between adjacent sorted peaks: minimum of the smoothed histogram of x between them."""
    from scipy.ndimage import gaussian_filter1d
    edges = np.arange(-P / 2, P / 2 + bw / 2, bw)
    h, _ = np.histogram(x, edges)
    hs = gaussian_filter1d(h.astype(float), sm / bw, mode="wrap")
    mid = 0.5 * (edges[1:] + edges[:-1])
    cuts = []
    for a, b in zip(centres[:-1], centres[1:]):
        m = (mid >= a) & (mid <= b)
        cuts.append(float(mid[m][np.argmin(hs[m])]) if m.any() else 0.5 * (a + b))
    return cuts


def classify(r, P=P):
    """Verdict on the run-recentred phases r (ns) of one split.  Returns dict(flag, k, separation_ns, weights, state_means, N, state)
    with state = per-input state index (-1 for non-finite or when not multistate)."""
    r = np.asarray(r, float)
    fin = np.isfinite(r)
    n = int(fin.sum())
    out = dict(flag="insufficient", k=0, separation_ns=np.nan, weights=[], state_means=[], N=n, state=np.full(r.size, -1, np.int8))
    if n < N_MIN:
        return out
    c = C.discreteness(r[fin], kind="phi", P=P, min_w=MIN_WEIGHT, dbic_min=DBIC_MIN)
    out["flag"], out["k"] = "ok", int(c.k)
    if c.k < 2:
        return out
    mu = C.circ_mean(r[fin], P)
    cen = np.asarray(c.centres, float)                      # relative to c.mu_c (the circular mean of r[fin])
    o = np.argsort(cen)
    cen, w = cen[o], np.asarray(c.weights, float)[o]
    d = np.diff(np.r_[cen, cen[0] + P])                    # circular gaps between adjacent states
    sep = float(np.min(np.minimum(d, P - d)))
    if w.min() < MIN_WEIGHT or sep < MIN_SEP_NS:
        return out | dict(k=1)
    x = C.fold(r - mu, P)
    cuts = _valley_cuts(x[fin], cen)
    st = np.full(r.size, -1, np.int8)
    st[fin] = np.searchsorted(np.asarray(cuts), x[fin]).astype(np.int8)
    means = [float(C.fold(mu + C.circ_mean(x[fin][st[fin] == j], P), P)) if (st[fin] == j).any() else np.nan for j in range(c.k)]
    return out | dict(flag="multistate", separation_ns=sep, weights=[float(v) for v in w], state_means=means, state=st)


_CACHE = {}


def _sample(run):
    """Elastic single-cluster sample of a run: r (run-recentred phi), split, ev_number."""
    if run not in _CACHE:
        t = K.table(run)
        d = K.residuals(t, sel=None, extra={"split": t["split"], "evn": t["ev_number"]})
        _CACHE.clear()
        _CACHE[run] = d
    return _CACHE[run]


def run_flags(run):
    """Per-split verdicts of a run: list of dict(split, flag, k, separation_ns, weights, state_means, N) and the per-event arrays."""
    d = _sample(run)
    rows, ev_s, ev_n, ev_st = [], [], [], []
    for s in np.unique(d["split"]):
        i = d["split"] == s
        v = classify(d["r"][i])
        st = v.pop("state")
        rows.append(dict(split=int(s), **v))
        keys, first = np.unique(d["evn"][i], return_index=True)        # one row per event (first cluster)
        ev_s.append(np.full(keys.size, s, np.int32))
        ev_n.append(keys.astype(np.int64))
        ev_st.append(st[first])
    cat = lambda a, dt: np.concatenate(a) if a else np.zeros(0, dt)    # noqa: E731
    return rows, dict(ev_split=cat(ev_s, np.int32), ev_number=cat(ev_n, np.int64), state=cat(ev_st, np.int8))


def rf_frame_flag(run, split):
    """Verdict of one run x split (module-pooled, see the module docstring): dict(k, separation_ns, weights, state_means, flag, N)."""
    for w in run_flags(run)[0]:
        if w["split"] == int(split):
            return {q: w[q] for q in ("k", "separation_ns", "weights", "state_means", "flag", "N")}
    return dict(k=0, separation_ns=np.nan, weights=[], state_means=[], flag="insufficient", N=0)


def write_run(run):
    rows, ev = run_flags(run)
    pad = lambda v: np.array(list(v) + [np.nan] * (KMAX - len(v)))     # noqa: E731
    os.makedirs(os.path.dirname(flags_path(run)), exist_ok=True)
    np.savez_compressed(flags_path(run), split=np.array([w["split"] for w in rows], np.int32),
                        flag=np.array([w["flag"] for w in rows]), k=np.array([w["k"] for w in rows], np.int8),
                        separation_ns=np.array([w["separation_ns"] for w in rows]), N=np.array([w["N"] for w in rows], np.int64),
                        weights=np.array([pad(w["weights"]) for w in rows]).reshape(-1, KMAX),
                        state_means=np.array([pad(w["state_means"]) for w in rows]).reshape(-1, KMAX), **ev)
    return rows


COLS = ["run", "run_type", "split", "flag", "k", "separation_ns", "weights", "state_means_ns", "N"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true", help="all runs (ct_common.RUNS, includes 24386)")
    ap.add_argument("--runs", type=int, nargs="*", default=[])
    args = ap.parse_args()
    runs = K.RUNS if args.all else args.runs
    if not runs:
        ap.error("give --all or --runs")
    f = lambda v, p: ",".join(f"{a:.{p}f}" for a in v)                  # noqa: E731
    table = []
    for run in runs:
        rows = write_run(run)
        for w in rows:
            table.append(dict(run=run, run_type=K.RUN_TYPE[run], split=w["split"], flag=w["flag"], k=w["k"],
                              separation_ns="" if not np.isfinite(w["separation_ns"]) else f"{w['separation_ns']:.3f}",
                              weights=f(w["weights"], 3), state_means_ns=f(w["state_means"], 3), N=w["N"]))
        cnt = {q: sum(w["flag"] == q for w in rows) for q in ("ok", "multistate", "insufficient")}
        print(f"{run} ({K.RUN_TYPE[run]}): {cnt}", flush=True)
    if args.all:
        with open(TSV, "w", newline="") as fh:
            fh.write(f"# rf_frame_flag.py --all: N>={N_MIN}, dBIC>={DBIC_MIN:g}, minor weight>={MIN_WEIGHT:g}, separation>={MIN_SEP_NS:g} ns; "
                     "elastic single-cluster sample, per-module run-level recentre\n")
            wr = csv.DictWriter(fh, COLS, delimiter="\t")
            wr.writeheader()
            wr.writerows(table)
        print("wrote", TSV)


if __name__ == "__main__":
    main()
